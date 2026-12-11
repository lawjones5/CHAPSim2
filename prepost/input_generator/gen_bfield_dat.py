#!/usr/bin/env python3
"""Generate CHAPSim2's cell-centred imposed magnetic field, in B_static units.

The file holds one record per cell: i, j, k, Bx, By, Bz, with 1-based cell
indices and comma-separated fields. With --format binary it instead writes a
28-byte header (magic CHAPBF01, version, nx, ny, nz, bytes/value) followed by
the Bx, By and Bz components as contiguous little-endian doubles, i fastest,
indices implied. Expressions always use physical Cartesian x, y, z; on a
cylindrical grid these are x, r*cos(theta), r*sin(theta), with lzz in radians.

Without --y-centres, the y/r grid is uniform. For a field depending on a
stretched coordinate, supply exactly ny whitespace-separated dm%yc/dm%rc
values in increasing order, with optional # comments (e.g. extract column 2
after the header of the solver's check_mesh_yc.dat). Bounds are still required.

Expressions are real and must be differentiable at the validation points.
They accept numeric constants, x/y/z, pi/e, + - * /, ** with a literal real
exponent, and sin, cos, tan, sinh, cosh, tanh, exp, log, sqrt (one argument).
Curl is checked with analytic derivatives at a fixed set of boundary and
interior points; this sampling is not a proof for arbitrary expressions.

The periodic_harmonic profile is the gradient of
phi = (A/k)*sinh(k*(y-y_ref))*sin(k*x+phase), k = 2*pi/lxx. It is both
curl-free and divergence-free, with equal values at x=0 and x=lxx, not
necessarily at the first and last cell centres.

Pipeline (see main()):
  1. parse and validate the command line;
  2. build one callable per field component (field_functions);
  3. verify curl (and, for periodic_harmonic, divergence) analytically at a
     fixed sample of points (verify_field);
  4. evaluate the components on the cell centres and write the file
     (write_field).

Why curl is checked: CHAPSim2 imposes B as a static field, so a nonzero curl
would imply a current source inside the fluid that the solver does not model.
"""

from array import array
import argparse
import ast
import itertools
import math
import operator
import os
from pathlib import Path
import struct
import sys
import tempfile
from typing import NamedTuple


class Jet(NamedTuple):
    """A value together with its gradient with respect to physical (x, y, z).

    This is a minimal forward-mode automatic-differentiation carrier: every
    expression node returns either a plain float (when no input is a Jet) or a
    Jet, so the same compiled expression can be evaluated for its value and,
    separately, for its analytic derivatives used by the curl check.
    """

    value: float
    gradient: tuple


def finite(value):
    """Reject NaN/Inf early so a bad expression fails at the offending point."""
    if not math.isfinite(value):
        raise ValueError("non-finite value or derivative")
    return value


def apply(function, partials, *args):
    """Evaluate ``function`` and propagate gradients by the chain rule.

    ``partials`` holds the analytic partial derivative of ``function`` with
    respect to each argument, in the same order as ``args``. Arguments that are
    plain floats contribute no gradient, so a constant sub-expression costs
    nothing extra.
    """
    if not any(isinstance(arg, Jet) for arg in args):
        return finite(function(*args))

    values = tuple(arg.value if isinstance(arg, Jet) else arg for arg in args)
    value = finite(function(*values))
    gradient = [0.0, 0.0, 0.0]
    for arg, partial in zip(args, partials):
        if isinstance(arg, Jet):
            slope = finite(partial(*values))
            for axis, derivative in enumerate(arg.gradient):
                gradient[axis] += slope * derivative
    return Jet(value, tuple(map(finite, gradient)))


# Binary operators: (value function, partials w.r.t. left and right argument).
# The partials are what make the chain rule in apply() exact rather than
# finite-differenced.
BINARY = {
    ast.Add: (operator.add, (lambda a, b: 1.0, lambda a, b: 1.0)),
    ast.Sub: (operator.sub, (lambda a, b: 1.0, lambda a, b: -1.0)),
    ast.Mult: (operator.mul, (lambda a, b: b, lambda a, b: a)),
    ast.Div: (operator.truediv, (lambda a, b: 1.0 / b, lambda a, b: -(a / b) / b)),
}
# Allowed unary functions: (value function, derivative). Anything not listed
# here is rejected by compile_expression, which keeps the accepted grammar
# small and auditable.
FUNCTIONS = {
    "sin": (math.sin, math.cos),
    "cos": (math.cos, lambda x: -math.sin(x)),
    "tan": (math.tan, lambda x: 1.0 / math.cos(x)**2),
    "sinh": (math.sinh, math.cosh),
    "cosh": (math.cosh, math.sinh),
    "tanh": (math.tanh, lambda x: 1.0 - math.tanh(x)**2),
    "exp": (math.exp, math.exp),
    "log": (math.log, lambda x: 1.0 / x),
    "sqrt": (math.sqrt, lambda x: 0.5 / math.sqrt(x)),
}


def compile_expression(text):
    """Turn a user expression string into a callable ``xyz -> float | Jet``.

    The AST parser is used instead of ``eval`` so only the documented grammar is
    reachable: numeric constants, x/y/z, pi/e, unary +/-, the four binary
    operators, ``**`` with a literal exponent, and the functions in FUNCTIONS.
    Each node is compiled into a closure, so evaluation is a tree walk with no
    re-parsing per point.
    """

    def build(node):
        # Numeric literal: a constant closure, no gradient.
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            value = finite(float(node.value))
            return lambda xyz: value
        # Coordinate or named constant.
        if isinstance(node, ast.Name):
            if node.id in ("x", "y", "z"):
                axis = "xyz".index(node.id)
                return lambda xyz: xyz[axis]
            if node.id in ("pi", "e"):
                value = getattr(math, node.id)
                return lambda xyz: value
            raise ValueError(f"unknown name {node.id!r}")
        # Unary plus is a no-op; unary minus negates value and gradient.
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            arg = build(node.operand)
            if isinstance(node.op, ast.UAdd):
                return arg
            return lambda xyz: apply(operator.neg, (lambda x: -1.0,), arg(xyz))
        if isinstance(node, ast.BinOp):
            left = build(node.left)
            # ``**`` needs a literal exponent so its derivative is known
            # analytically; a general exponent would need log/exp rewriting.
            if isinstance(node.op, ast.Pow):
                try:
                    exponent = ast.literal_eval(node.right)
                except ValueError:
                    raise ValueError("exponent must be a literal real number") from None
                if type(exponent) not in (int, float):
                    raise ValueError("exponent must be a literal real number")
                exponent = finite(float(exponent))
                return lambda xyz: apply(
                    lambda x: math.pow(x, exponent),
                    (lambda x: 0.0 if exponent == 0.0 else exponent * math.pow(x, exponent - 1.0),),
                    left(xyz),
                )
            if type(node.op) in BINARY:
                right = build(node.right)
                function, partials = BINARY[type(node.op)]
                return lambda xyz: apply(function, partials, left(xyz), right(xyz))
        # Single-argument call from the whitelist.
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id in FUNCTIONS and len(node.args) == 1 and not node.keywords):
            function, derivative = FUNCTIONS[node.func.id]
            arg = build(node.args[0])
            return lambda xyz: apply(function, (derivative,), arg(xyz))
        raise ValueError(f"unsupported {type(node).__name__} in expression")

    return build(ast.parse(text.strip(), mode="eval").body)


def harmonic_component(amplitude, k, y_ref, phase, axial):
    """One Cartesian component of the periodic_harmonic field.

    With u = k*x + phase and v = k*(y - y_ref), the axial (x) component is
    A*cosh(v)*cos(u) and the transverse (y) component is A*sinh(v)*sin(u);
    these are d(phi)/dx and d(phi)/dy for the scalar potential in the module
    docstring. ``axial`` selects which of the two is returned, so the same
    routine serves both components and the z component is identically zero.

    When called with a Jet argument the derivatives are supplied directly from
    the factored expressions rather than through apply(), so the exact
    cancellation of curl and divergence is not spoiled by roundoff.
    """

    def component(xyz):
        x, y, _ = xyz
        differentiate = isinstance(x, Jet)
        if differentiate:
            x, y = x.value, y.value
        u = k * x + phase
        v = k * (y - y_ref)
        if axial:
            value = finite(amplitude * math.cosh(v) * math.cos(u))
        else:
            value = finite(amplitude * math.sinh(v) * math.sin(u))
        if differentiate:
            # Use the same factored derivatives so exact cancellations do not
            # leave a roundoff residual that grows with field magnitude.
            diagonal = finite(k * (amplitude * math.cosh(v) * math.sin(u)))
            mixed = finite(k * (amplitude * math.sinh(v) * math.cos(u)))
            gradient = (-diagonal, mixed, 0.0) if axial else (mixed, diagonal, 0.0)
            return Jet(value, gradient)
        return value

    return component


def field_functions(args, y_bounds):
    """Build the three component callables for the selected profile.

    Returns a 3-tuple (Bx, By, Bz), each a callable taking a physical
    Cartesian point. ``uniform`` ignores the point, ``periodic_harmonic`` uses
    the analytic potential above, and ``expr`` compiles the three user
    expressions.
    """
    if args.profile == "uniform":
        return tuple(lambda xyz, value=value: value for value in (args.Bx, args.By, args.Bz))
    if args.profile == "periodic_harmonic":
        # Default reference plane: the Cartesian y midpoint, or the axis for a
        # cylindrical grid (where sinh(0) = 0 keeps the field finite at r = 0).
        y_ref = args.y_ref
        if y_ref is None:
            y_ref = 0.0 if args.coordinates == "cylindrical" else sum(y * 0.5 for y in y_bounds)
        k = finite(math.tau / args.lxx)
        # Reduce the phase to one period so large inputs stay well conditioned.
        phase = math.remainder(args.phase, math.tau)
        return (harmonic_component(args.amplitude, k, y_ref, phase, axial=True),
                harmonic_component(args.amplitude, k, y_ref, phase, axial=False),
                lambda xyz: 0.0)

    # expr profile: compile each component separately so the error message can
    # name the offending one.
    field = []
    for component, text in zip(("Bx", "By", "Bz"), (args.expr_bx, args.expr_by, args.expr_bz)):
        try:
            field.append(compile_expression(text))
        except (ArithmeticError, ValueError, SyntaxError, RecursionError) as error:
            raise ValueError(f"invalid {component} expression: {error}") from error
    return field


def field_value(function, component, xyz):
    """Evaluate one component, re-raising failures with the point attached."""
    try:
        return function(xyz)
    except (ArithmeticError, ValueError, RecursionError) as error:
        point = tuple(arg.value if isinstance(arg, Jet) else arg for arg in xyz)
        raise ValueError(f"invalid {component} at (x, y, z) = {point}: {error}") from error


def physical_point(x, y, z, cylindrical):
    """Map grid coordinates to the physical Cartesian point used by expressions.

    On a cylindrical grid y is the radius and z the azimuth, so the point is
    (x, r*cos(theta), r*sin(theta)); on a Cartesian grid it is the identity.
    """
    return (x, y * math.cos(z), y * math.sin(z)) if cylindrical else (x, y, z)


def verify_field(field, bounds, cylindrical, eps, check_divergence):
    """Check that the field is curl-free (and optionally divergence-free).

    Each component is evaluated at a fixed lattice of points spanning the
    domain, with the coordinates seeded as unit-basis Jets so the returned
    gradient is the analytic Jacobian dB_i/dx_j. The curl components
    (dBz/dy - dBy/dz, dBx/dz - dBz/dx, dBy/dx - dBx/dy) and, when requested,
    the divergence are then compared against ``eps``.

    The sample set is fixed and independent of the mesh, so this is a strong
    sanity check rather than a proof for arbitrary expressions.
    """
    # Include corners, faces and off-centre interior points, independent of mesh spacing.
    fractions = (0.0, 0.19, 0.5, 0.73, 1.0)
    samples = [(lo, *(lo + f * (hi - lo) for f in fractions[1:-1]), hi) for lo, hi in bounds]
    unit_vectors = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    max_curl = max_div = 0.0
    for x, y, z in itertools.product(*samples):
        # Seed the physical point with the Cartesian basis so the gradient of
        # each component is taken with respect to physical x, y, z.
        xyz = tuple(Jet(value, basis) for value, basis in
                    zip(physical_point(x, y, z, cylindrical), unit_vectors))
        derivatives = []
        for function, component in zip(field, ("Bx", "By", "Bz")):
            value = field_value(function, component, xyz)
            derivatives.append(value.gradient if isinstance(value, Jet) else (0.0, 0.0, 0.0))
        # Row i of the Jacobian: (dB_i/dx, dB_i/dy, dB_i/dz).
        (bxx, bxy, bxz), (byx, byy, byz), (bzx, bzy, bzz) = derivatives
        max_curl = max(max_curl, *(abs(finite(c)) for c in (bzy - byz, bxz - bzx, byx - bxy)))
        if check_divergence:
            max_div = max(max_div, abs(finite(bxx + byy + bzz)))

    if max_curl > eps:
        raise ValueError(f"max analytic curl component {max_curl:.6g} exceeds --curl-eps {eps:.6g}; "
                         "a nonzero curl implies imposed current in the fluid")
    if max_div > eps:
        raise ValueError(f"max analytic divergence {max_div:.6g} exceeds --curl-eps {eps:.6g}")
    return max_curl, max_div


def uniform_centres(lo, hi, count):
    """Cell centres of a uniform grid of ``count`` cells spanning [lo, hi]."""
    step = (hi - lo) / count
    return [(i * step + 0.5 * step) + lo for i in range(count)]


def read_centres(path, count, lo, hi):
    """Read exact y/r cell centres from a file, for stretched meshes.

    Accepts any whitespace-separated numbers, Fortran D exponents, and #
    comments, so a column of the solver's check_mesh_yc.dat can be used
    directly. The values must be strictly increasing and lie inside (lo, hi).
    """
    with path.open(encoding="utf-8") as stream:
        values = [finite(float(word.replace("D", "e").replace("d", "e")))
                  for line in stream for word in line.partition("#")[0].split()]
    if len(values) != count:
        raise ValueError(f"{path}: expected {count} y/r centres, found {len(values)}")
    if not all(a < b for a, b in zip((lo, *values), (*values, hi))):
        raise ValueError(f"{path}: y/r centres must be strictly increasing inside ({lo}, {hi})")
    return values


BINARY_MAGIC = b"CHAPBF01"
BINARY_VERSION = 1
BINARY_BYTES = 8
BINARY_CHUNK = 1_000_000


def _write_doubles(stream, values):
    """Write a block as little-endian doubles (native on every supported target)."""
    if sys.byteorder != "little":
        values.byteswap()
    stream.write(values.tobytes())


def write_field(output, field, centres, cylindrical, precision, output_format="ascii"):
    """Evaluate the field on the cell centres and write the CHAPSim2 file.

    ASCII: a comment line, then one record per cell, ``i,j,k,Bx,By,Bz`` with
    1-based cell indices and ``precision`` significant digits.

    Binary: the ``CHAPBF01`` header (version, ``nx``, ``ny``, ``nz``, bytes per
    value), then the Bx, By and Bz blocks as contiguous little-endian doubles
    with i fastest, then j, then k.
    """
    xs, ys, zs = centres
    temporary = None
    try:
        # Write to a temporary file in the destination directory and rename on
        # success, so a failed evaluation never leaves a truncated bfield.dat.
        if output_format == "binary":
            with tempfile.NamedTemporaryFile(mode="wb", dir=output.parent, delete=False) as stream:
                temporary = Path(stream.name)
                stream.write(struct.pack("<8s5i", BINARY_MAGIC, BINARY_VERSION,
                                         len(xs), len(ys), len(zs), BINARY_BYTES))
                for function, component in zip(field, ("Bx", "By", "Bz")):
                    chunk = array("d")
                    for z in zs:
                        for y in ys:
                            for x in xs:
                                chunk.append(field_value(function, component,
                                                         physical_point(x, y, z, cylindrical)))
                                if len(chunk) >= BINARY_CHUNK:
                                    _write_doubles(stream, chunk)
                                    chunk = array("d")
                    if chunk:
                        _write_doubles(stream, chunk)
        else:
            with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", newline="\n",
                                             dir=output.parent, delete=False) as stream:
                temporary = Path(stream.name)
                stream.write("# CHAPSim2 cell-centred Cartesian B: i,j,k,Bx,By,Bz\n")
                for k, z in enumerate(zs, start=1):
                    for j, y in enumerate(ys, start=1):
                        for i, x in enumerate(xs, start=1):
                            point = physical_point(x, y, z, cylindrical)
                            vector = [field_value(function, component, point)
                                      for function, component in zip(field, ("Bx", "By", "Bz"))]
                            stream.write(f"{i},{j},{k}," +
                                         ",".join(f"{value:.{precision}g}" for value in vector) + "\n")
        os.replace(temporary, output)
    finally:
        # Remove the temporary file if anything above raised.
        if temporary is not None and temporary.exists():
            temporary.unlink()


def main():
    # --- Command line -----------------------------------------------------
    # allow_abbrev=False keeps option names unambiguous; the epilog repeats the
    # Cartesian-coordinate convention because it is the easiest thing to get
    # wrong in cylindrical mode.
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], allow_abbrev=False,
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                                     epilog="Expressions use physical Cartesian x, y, z, even in "
                                            "cylindrical mode: (x, r*cos(theta), r*sin(theta)).")
    # Grid size and domain extents.
    for axis in "xyz":
        parser.add_argument(f"--n{axis}", type=int, required=True, help=f"cell count along {axis}")
    parser.add_argument("--lxx", type=float, required=True, help="axial length")
    parser.add_argument("--lzz", type=float, required=True, help="spanwise length or azimuthal extent in radians")
    # Geometry: Cartesian y bounds or cylindrical radii, plus optional exact
    # centres for a stretched mesh.
    parser.add_argument("--coordinates", choices=("cartesian", "cylindrical"), default="cartesian",
                        help="sampling geometry")
    parser.add_argument("--lyb", type=float, help="lower y bound (required in Cartesian mode)")
    parser.add_argument("--lyt", type=float, help="upper y bound (required in Cartesian mode)")
    parser.add_argument("--r-inner", type=float, help="inner radius (required in cylindrical mode)")
    parser.add_argument("--r-outer", type=float, help="outer radius (required in cylindrical mode)")
    parser.add_argument("--y-centres", type=Path, help="exact y/r centres instead of uniform centres; "
                                                    "ny increasing whitespace-separated values, # comments allowed")
    # Profile selection and its per-profile parameters.
    parser.add_argument("--profile", choices=("uniform", "expr", "periodic_harmonic"), default="uniform",
                        help="imposed-field profile")
    for axis in "xyz":
        parser.add_argument(f"--B{axis}", type=float, default=0.0, help=f"uniform B{axis} component")
        parser.add_argument(f"--expr-b{axis}", default="0", help=f"Cartesian B{axis} expression (expr profile)")
    parser.add_argument("--amplitude", type=float, default=1.0, help="periodic_harmonic amplitude A")
    parser.add_argument("--y-ref", type=float, help="periodic_harmonic reference y; defaults to the "
                                                 "Cartesian y midpoint or zero for cylindrical grids")
    parser.add_argument("--phase", type=float, default=0.0, help="periodic_harmonic phase in radians")
    # Output formatting and the curl/divergence acceptance tolerance.
    parser.add_argument("--precision", type=int, choices=range(1, 18), metavar="1..17", default=17,
                        help="significant decimal digits per value (ASCII only)")
    parser.add_argument("--format", choices=("ascii", "binary"), default="ascii",
                        help="output encoding: ASCII per-cell records or binary header+blocks")
    parser.add_argument("--curl-eps", type=float, default=1e-12,
                        help="absolute tolerance for analytic curl and periodic_harmonic divergence")
    parser.add_argument("-o", "--output", type=Path, default=Path("bfield.dat"), help="output file")
    args = parser.parse_args()

    # --- Resolve geometry -------------------------------------------------
    # y is the wall-normal coordinate in Cartesian mode and the radius in
    # cylindrical mode; both are handled by the same y_bounds pair.
    cylindrical = args.coordinates == "cylindrical"
    y_bounds = (args.r_inner, args.r_outer) if cylindrical else (args.lyb, args.lyt)
    if None in y_bounds:
        parser.error("provide --r-inner and --r-outer" if cylindrical else "provide --lyb and --lyt")

    # --- Validate, build, verify, write -----------------------------------
    # All input errors are funnelled into parser.error so the user gets a usage
    # message rather than a traceback.
    try:
        # Reject NaN/Inf anywhere on the command line.
        for name, value in vars(args).items():
            if isinstance(value, float) and not math.isfinite(value):
                raise ValueError(f"{name.replace('_', '-')} must be finite")
        if min(args.nx, args.ny, args.nz) < 1 or min(args.lxx, args.lzz) <= 0.0:
            raise ValueError("cell counts and --lxx/--lzz must be positive")
        lo, hi = y_bounds
        if not math.isfinite(hi - lo) or lo >= hi or (cylindrical and lo < 0.0):
            raise ValueError("y/r bounds must define a finite positive span, with nonnegative radii")
        if args.curl_eps < 0.0:
            raise ValueError("--curl-eps must be nonnegative")
        # Physical extent of the domain in each direction.
        bounds = ((0.0, args.lxx), y_bounds, (0.0, args.lzz))
        # Cell centres per direction; only y/r may be non-uniform.
        centres = [uniform_centres(*bounds[0], args.nx),
                   read_centres(args.y_centres, args.ny, lo, hi) if args.y_centres else
                   uniform_centres(lo, hi, args.ny),
                   uniform_centres(*bounds[2], args.nz)]
        field = field_functions(args, y_bounds)
        # Divergence is only meaningful to check for the constructed profile.
        harmonic = args.profile == "periodic_harmonic"
        max_curl, max_div = verify_field(field, bounds, cylindrical, args.curl_eps, harmonic)
        write_field(args.output, field, centres, cylindrical, args.precision, args.format)
    except (ArithmeticError, ValueError, OSError) as error:
        parser.error(str(error))

    # --- Report -----------------------------------------------------------
    # Echo the measured residuals so the user can see how close the field came
    # to the tolerance, not just that it passed.
    residual = f"max analytic curl component = {max_curl:.6g}"
    if harmonic:
        residual += f", max analytic divergence = {max_div:.6g}"
    print(f"Wrote {args.output} ({args.nx} x {args.ny} x {args.nz}, {args.format}); "
          f"{residual} (tolerance {args.curl_eps:.6g})")


if __name__ == "__main__":
    main()

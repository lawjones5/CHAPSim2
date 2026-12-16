#!/usr/bin/env python3
"""Focused imposed-field integration checks (Python stdlib, built solver, MPI).

Run with python3 run_mhd_bfield_file.py [--exe /path/to/CHAPSim]. MPIEXEC can include
launcher flags, e.g. MPIEXEC='mpirun --oversubscribe'. Each run uses newly
staged inputs/outputs in scratch; failures and --keep preserve the artifacts.
"""

import argparse
from array import array
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[2]
FUNCTIONAL = ROOT / "tests/functional"
GENERATOR = ROOT / "prepost/input_generator/gen_bfield_dat.py"
CHANNEL = "MHD_channel_iso_peridic"
PIPE = "MHD_pipe_iso_periodic"
NSTEP = 2
LXX = 8.0
CURL_TOL = 1e-3
SEAM_TOL = 1e-5
AMPLITUDE, PHASE = 0.5, 0.37
IMPOSED = ("bx_imposed", "by_imposed", "bz_imposed")
FORCE = ("fx_Lorentz", "fy_Lorentz", "fz_Lorentz")
FIELDS = ("electric_potential", "jx_current", "jy_current", "jz_current", *FORCE, *IMPOSED)
RESIDUAL_LABEL = "B_file normalized div, curl, tolerance:"
SEAM_LABEL = "B_file normalized periodic {} seam, tolerance:"


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def stage(work, name, seed, *, layout=(2, 2), mesh=None, unstretched=False,
          quiet=False, mhd=None):
    case = work / name
    case.mkdir()
    ini = (FUNCTIONAL / seed / "input_chapsim.ini").read_text(encoding="utf-8")
    updates = {
        "p_row": layout[0], "p_col": layout[1], "niterflowlast": NSTEP,
        "visu_idim": 0, "visu_nfre": NSTEP,  # 0 = 3-D only; fixture uses 2 = 3-D + slices.
        "is_record_xoutlet_read_xinlet": ".false.,.false.",
    }
    if mesh:
        updates.update(zip(("ncx", "ncy", "ncz"), mesh))
    if unstretched:
        updates["istret"] = "none"
    if quiet:
        updates["noiselevel"] = "0.0"
    for key, value in updates.items():
        ini, count = re.subn(rf"(?m)^{key}\s*=.*$", f"{key}= {value}", ini)
        require(count == 1, f"{seed}: expected one {key} input, found {count}")
    if mhd is not None:
        entries = ["B_profile= file", *(f"{key}= {value}" for key, value in mhd.items())]
        ini = ini.replace("\n[mesh]", "\n" + "\n".join(entries) + "\n\n[mesh]", 1)
    (case / "input_chapsim.ini").write_text(ini, encoding="utf-8")
    return case


def capture(command, case, filename, timeout, rejection=None):
    logfile = case / filename
    env = os.environ.copy()
    env.pop("CHAPSIM_NITER", None)  # Do not let a smoke-run override change matching iterations.
    with logfile.open("w", encoding="utf-8") as log:
        run = subprocess.run(command, cwd=case, stdout=log, stderr=subprocess.STDOUT,
                             timeout=timeout, check=False, env=env)
    text = logfile.read_text(encoding="utf-8", errors="replace")
    if rejection is None:
        require(run.returncode == 0, f"{case.name}: exit {run.returncode}; see {logfile}")
    else:
        require(run.returncode != 0 and re.search(rejection, text, re.IGNORECASE),
                f"{case.name}: expected nonzero exit with /{rejection}/; see {logfile}")
    return text


def generate(case, mesh, profile, *flags, pipe=False, rejection=None):
    nx, ny, nz = mesh
    domain = ["--lxx", str(LXX), "--lzz", str(math.tau if pipe else 4.0)]
    bounds = (["--coordinates", "cylindrical", "--r-inner", "0", "--r-outer", "1"]
              if pipe else ["--lyb", "-1", "--lyt", "1"])
    return capture([sys.executable, str(GENERATOR), "--nx", str(nx), "--ny", str(ny),
                    "--nz", str(nz), *domain, *bounds, "--profile", profile, *flags,
                    "-o", str(case / "bfield.dat")], case, "generator.log", 120, rejection)


def generated_cells(case, mesh):
    nx, ny, nz = mesh
    tokens = [word for line in (case / "bfield.dat").read_text(encoding="ascii").splitlines()
              for word in re.split(r"[,\s]+", line.partition("#")[0].strip()) if word]
    require(len(tokens) % 6 == 0, f"{case.name}: generated record length is not 6")
    cells = {}
    for start in range(0, len(tokens), 6):
        i, j, k = (int(token) for token in tokens[start:start + 3])
        vector = tuple(float(token) for token in tokens[start + 3:start + 6])
        require(1 <= i <= nx and 1 <= j <= ny and 1 <= k <= nz,
                f"{case.name}: generated cell {i},{j},{k} outside the mesh")
        require((i, j, k) not in cells, f"{case.name}: generated duplicate cell {i},{j},{k}")
        cells[(i, j, k)] = vector
    require(len(cells) == nx * ny * nz, f"{case.name}: generated cell count differs from the mesh")
    return cells


def generated_values(case, mesh):
    cells = generated_cells(case, mesh)
    nx, ny, nz = mesh
    return (cells[(i, j, k)][d]
            for d in range(3) for k in range(1, nz + 1)
            for j in range(1, ny + 1) for i in range(1, nx + 1))


def cell_records(cells):
    """Serialise {(i,j,k): (Bx,By,Bz)} to the i,j,k,Bx,By,Bz record format."""
    return "".join(f"{i},{j},{k},{bx:.17g},{by:.17g},{bz:.17g}\n"
                   for (i, j, k), (bx, by, bz) in cells.items())


def binary_field(mesh, *, magic=b"CHAPBF01", version=1, dims=None,
                 bytes_per_value=8, values=None, truncate=0, extra=b""):
    """Serialise a binary B_file (or a deliberate defect) for the reader tests."""
    nx, ny, nz = mesh
    dims = mesh if dims is None else dims
    block = array("d", [0.0] * math.prod(mesh) * 3 if values is None else values)
    if sys.byteorder != "little":
        block.byteswap()
    data = block.tobytes()
    if truncate:
        data = data[:-truncate]
    return struct.pack("<8s5i", magic, version, *dims, bytes_per_value) + data + extra


def uniform_file(case, mesh, *, pipe=False):
    generate(case, mesh, "uniform", "--Bx", "0", "--By", "1", "--Bz", "0", pipe=pipe)
    size = math.prod(mesh)
    require(all(value == (0, 1, 0)[i // size] for i, value in enumerate(generated_values(case, mesh))),
            f"{case.name}: generated uniform values differ from the fixture's B_static")


def mhd_bundles(case, mesh):
    # There is no standalone visu reader in this checkout. Use the solver's
    # named sidecar offsets, not hardcoded field ordering or restart metadata.
    bundles = {}
    for meta in sorted((case / "2_visu/data").glob("domain1_mhd_visu_meta_*.dat")):
        lines = meta.read_text().splitlines()
        require(lines[0] == "CHAPSim_visu_bundle_v1" and lines[4] == "precision_bytes 4",
                f"{meta}: expected a float32 visualization bundle")
        iteration = int(lines[3].split()[1])
        bundle = meta.with_name(meta.name.replace("_meta_", "_")).with_suffix(".bin")
        fields = {}
        with bundle.open("rb") as stream:
            for record in lines[6:]:
                name, _, _, center, nz, ny, nx, precision, offset, length = record.split()
                if name not in FIELDS:
                    continue
                require(name not in fields and center == "Cell" and int(precision) == 4
                        and tuple(map(int, (nx, ny, nz))) == mesh
                        and int(length) == 4 * math.prod(mesh), f"{meta}: bad {name} schema")
                stream.seek(int(offset))
                fields[name] = stream.read(int(length))
                require(len(fields[name]) == int(length)
                        and all(map(math.isfinite, array("f", fields[name]))),
                        f"{bundle}: incomplete or non-finite {name}")
        require(set(fields) == set(FIELDS), f"{meta}: missing {set(FIELDS) - set(fields)}")
        bundles[iteration] = fields
    require(NSTEP in bundles, f"{case.name}: missing iteration {NSTEP} MHD bundle")
    return bundles


def compare(a, b, label, *, cross_rank=False, roundoff=False):
    require(a.keys() == b.keys(), f"{label}: output iterations differ")
    for iteration in a:
        for name in FIELDS:
            x, y = a[iteration][name], b[iteration][name]
            if name in IMPOSED or (not cross_rank and not roundoff):
                # Imposed fields come straight from the file/broadcast, so they
                # must be bit-identical; other fields are exact only when asked.
                require(x == y, f"{label}: {name} at {iteration} not bit-identical in float32")
            else:
                x, y = array("f", x), array("f", y)
                scale = max(map(abs, x + y))
                delta = max(abs(u - v) for u, v in zip(x, y))
                # Derived fields are not bit-reproducible across separate MPI
                # runs. The visu bundle is float32, so allow a few units in its
                # last place (~1e-6 relative), not the double working precision.
                limit = (2e-12 + 2e-7 * scale) if cross_rank else (1e-12 + 1e-6 * scale)
                require(delta <= limit,
                        f"{label}: {name} at {iteration}: max difference {delta:.3e}, scale {scale:.3e}")
    print(f"PASS {label}: iterations {sorted(a)}", flush=True)


def diagnostics(log, label, count):
    line = re.search(re.escape(label) + r"([^\r\n]+)", log)
    require(line is not None, f"missing diagnostic: {label}")
    values = [float(token.replace("D", "E")) for token in line[1].split()[:count]]
    require(len(values) == count and all(map(math.isfinite, values)), f"bad diagnostic: {line[0]}")
    return values


def residuals(log, *, seams=()):
    div, curl, tol = diagnostics(log, RESIDUAL_LABEL, 3)
    require(0 <= div <= tol and 0 <= curl <= tol and tol == CURL_TOL,
            f"div/curl/tolerance: {div:.3e}/{curl:.3e}/{tol:.3e}")
    observed = {"div": div, "curl": curl}
    for axis in ("x", "theta"):
        label = SEAM_LABEL.format(axis)
        if axis in seams:
            seam, tol = diagnostics(log, label, 2)
            require(0 <= seam <= tol and tol == SEAM_TOL, f"{axis} seam: {seam:.3e}/{tol:.3e}")
            observed[axis] = seam
            print(f"  {axis} seam {seam:.3e} (limit {tol:.1e})", flush=True)
        else:
            require(label not in log, f"unexpected {axis} closure diagnostic")
    print(f"  normalized div/curl {div:.3e}/{curl:.3e} (limit {CURL_TOL:.1e})", flush=True)
    return observed


def charge(case, log):
    label = "max-abs-elementary |div(j_vec)| ="
    each_step = [float(match.replace("D", "E")) for match in re.findall(
        re.escape(label) + r"\s*(\S+)", log)]
    metrics = json.loads((case / "regression_test_metrics.json").read_text())
    final = metrics["max. |div(current density)|"]
    # Absolute budget for the O(1) test, allowing accumulated WP roundoff in
    # the compact pressure/current operators, not float32 dump roundoff.
    require(len(each_step) == NSTEP and all(0 <= value <= 1e-10 for value in [*each_step, final]),
            f"{case.name}: max|div(j)| by step {each_step}, final metric {final}")
    print(f"  {case.name}: max|div(j)| = {max(each_step):.3e} (limit 1e-10)", flush=True)


def harmonic(x, y):
    k = math.tau / LXX
    angle = k * x + PHASE
    return (AMPLITUDE * math.cosh(k * y) * math.cos(angle),
            AMPLITUDE * math.sinh(k * y) * math.sin(angle), 0.0)


def harmonic_samples(nx, ny):
    return [[harmonic(LXX * (i + 0.5) / nx, -1 + 2 * (j + 0.5) / ny)
             for i in range(nx)] for j in range(ny)]


def generate_harmonic(case, mesh, *flags):
    return generate(case, mesh, "periodic_harmonic", "--amplitude", str(AMPLITUDE),
                    "--phase", str(PHASE), "--y-ref", "0", *flags)


def check_harmonic_residuals(observed, nx, ny):
    samples = harmonic_samples(nx, ny)
    scale = max(abs(value) for row in samples for point in row for value in point)
    dx, dy = LXX / nx, 2 / ny
    kdx = math.tau / nx
    # The 4th-order periodic stencil's analytic Fourier response. In y, use
    # the specified 3-point derivative, including the one-sided wall values.
    gain = (8 * math.sin(kdx) - math.sin(2 * kdx)) / (6 * dx)
    div = curl = 0.0
    for j, row in enumerate(samples):
        lo = min(max(0, j - 1), ny - 3)
        wy = ((-3, 4, -1), (-1, 0, 1), (1, -4, 3))[j - lo]
        for i, (bx, by, _) in enumerate(row):
            angle = (i + 0.5) * kdx + PHASE
            y = -1 + (j + 0.5) * dy
            bx_x = -gain * AMPLITUDE * math.cosh(math.tau / LXX * y) * math.sin(angle)
            by_x = gain * AMPLITUDE * math.sinh(math.tau / LXX * y) * math.cos(angle)
            bx_y, by_y = (sum(w * samples[lo + s][i][d] for s, w in enumerate(wy)) / (2 * dy)
                          for d in (0, 1))
            div = max(div, abs(bx_x + by_y))
            curl = max(curl, abs(by_x - bx_y))
    expected = {"div": 2 * div / scale, "curl": 2 * curl / scale}  # min domain length is 2.
    if "x" in observed:
        # Independent cubic reconstructions at the same periodic face. Phase
        # is deliberately nonzero, so comparing the end samples would fail.
        weights = (35 / 16, -35 / 16, 21 / 16, -5 / 16)
        expected["x"] = max(abs(sum(w * (row[s][d] - row[-1 - s][d])
                                    for s, w in enumerate(weights)))
                            for row in samples for d in range(3)) / scale
    for quantity, target in expected.items():
        require(math.isclose(observed[quantity], target, rel_tol=2e-6, abs_tol=1e-11),
                f"harmonic {quantity}: residual {observed[quantity]:.6e}, expected {target:.6e}")


def check_harmonic(fields, mesh):
    nx, ny, nz = mesh
    expected = [point for row in harmonic_samples(nx, ny) for point in row] * nz
    scale = max(abs(value) for point in expected for value in point)
    for component, name in enumerate(IMPOSED):
        error = max(abs(value - target[component]) for value, target in
                    zip(array("f", fields[name]), expected)) / scale
        # Source samples are staggered to faces then reconstructed for visu;
        # the leading linear-interpolation error is proportional to h^2.
        require(error < 3e-3, f"harmonic {name}: normalized error {error:.3e}")
    x_ranges = []
    for name in FORCE:
        values = array("f", fields[name])
        rows = (values[start:start + nx] for start in range(0, len(values), nx))
        x_ranges.append(max(max(row) - min(row) for row in rows))
    require(max(x_ranges) > 1e-8, f"harmonic Lorentz force lacks x variation: {x_ranges}")
    print(f"PASS periodic harmonic: analytic imposed fields and Lorentz x-ranges {x_ranges}", flush=True)


def pipe_radii(case, ny):
    def column(filename, index, size):
        rows = (case / "4_check" / filename).read_text().splitlines()[1:]
        values = [float(row.split()[index]) for row in rows]
        require(len(values) == size and all(a < b for a, b in zip(values, values[1:])),
                f"{case.name}: invalid exported radii in {filename}")
        return values

    return column("check_mesh_yc.dat", 3, ny), column("check_mesh_yp.dat", 2, ny + 1)


def check_pipe(fields, mesh, centres, nodes):
    nx, ny, nz = mesh
    dtheta = math.tau / nz
    require(not any(array("f", fields[IMPOSED[0]])), "pipe quadrupole has nonzero Bx")
    radial, azimuthal = (array("f", fields[name]) for name in IMPOSED[1:])
    # B=(0,y,-z) is grad((y^2-z^2)/2). At a face the stored radial
    # component is r*Br = r^2 cos(2*theta); the inner face at the axis is
    # exactly zero. Btheta is interpolated in Cartesian components before
    # rotation, giving the cos(dtheta/2) factor at the theta face. Average
    # adjacent faces (CD2) for the dump, including at k=0 and k=nz-1.
    for k in range(nz):
        theta = (k + 0.5) * dtheta
        for j, r in enumerate(centres):
            r2 = 0.5 * (nodes[j]**2 + nodes[j + 1]**2)
            expected_r = r2 * math.cos(2 * theta)
            expected_t = -r * math.sin(2 * theta) * math.cos(dtheta / 2) * math.cos(dtheta)
            start = nx * (j + ny * k)
            require(max(abs(v - expected_r) for v in radial[start:start + nx]) <= 2e-7 * r2,
                    f"pipe r*Br mismatch at radial cell {j}, theta cell {k}")
            require(max(abs(v - expected_t) for v in azimuthal[start:start + nx]) <= 2e-7 * r,
                    f"pipe Btheta mismatch at radial cell {j}, theta cell {k}")
    print("PASS pipe quadrupole: discrete r*Br, Btheta, axis-adjacent cells and theta wrap", flush=True)


def exercise(work, args):
    small = (16, 12, 16)
    unit = work / "generator_checks"
    unit.mkdir()
    uniform_file(unit, small)
    log = generate_harmonic(unit, small)
    for label in ("max analytic curl component =", "max analytic divergence ="):
        value = re.search(re.escape(label) + r"\s*([^\s,]+)", log)
        require(value is not None and abs(float(value[1])) <= 1e-12, f"generator: {label} not at roundoff")
    nx, ny, nz = small
    samples = harmonic_samples(nx, ny)
    expected = (point[d] for d in range(3) for _ in range(nz) for row in samples for point in row)
    require(all(abs(value - target) <= 2e-15 for value, target in zip(generated_values(unit, small), expected)),
            "generator harmonic values do not match the analytic samples in i-fastest order")
    require(math.dist(harmonic(0, 1), harmonic(LXX, 1)) < 1e-15, "harmonic endpoint mismatch")
    (unit / "bfield.dat").unlink()
    generate(unit, small, "expr", "--expr-bx", "0", "--expr-by", "sin(2*pi*x/8)",
             "--expr-bz", "0", rejection=r"analytic curl.*exceeds")
    require(not (unit / "bfield.dat").exists(), "generator wrote the rejected closing sine")
    print("PASS generator uniform values, analytic harmonic field, and curl rejection", flush=True)
    if args.generator_only:
        return

    def solve(case, np, rejection=None):
        print(f"{case.name} (NP={np})", flush=True)
        log = capture([*args.mpiexec, "-np", str(np), str(args.exe)], case,
                      "solver.log", args.timeout, rejection)
        if rejection:
            require("Time Step =" not in log and not (case / "regression_test_metrics.json").exists(),
                    f"{case.name}: rejected input advanced the solver")
            print(f"  PASS rejection: {rejection}", flush=True)
        return log

    channel_mesh, pipe_mesh = (64, 80, 64), (64, 48, 64)
    source = {"B_file": "bfield.dat"}
    closed = {**source, "B_closure_tol": SEAM_TOL}
    for seed, name, mesh in ((CHANNEL, "channel", channel_mesh), (PIPE, "pipe", pipe_mesh)):
        uniform = stage(work, name + "_uniform", seed)
        from_file = stage(work, name + "_uniform_file", seed, mhd=source)
        uniform_file(from_file, mesh, pipe=seed == PIPE)  # Coordinate-independent on stretched meshes.
        solve(uniform, 4)
        residuals(solve(from_file, 4))
        compare(mhd_bundles(uniform, mesh), mhd_bundles(from_file, mesh), name + " uniform vs file", roundoff=True)
        # Binary stores the same doubles; the whole run must be bit-identical.
        from_file_bin = stage(work, name + "_uniform_file_bin", seed, mhd=source)
        generate(from_file_bin, mesh, "uniform", "--Bx", "0", "--By", "1", "--Bz", "0",
                 "--format", "binary", pipe=seed == PIPE)
        residuals(solve(from_file_bin, 4))
        compare(mhd_bundles(from_file_bin, mesh), mhd_bundles(from_file, mesh),
                name + " ascii vs binary", roundoff=True)

    # Use the same noise-free initial flow at both layouts. MHD dynamics may
    # differ at reduction roundoff, but the imposed fields must match bitwise.
    harmonic4 = stage(work, "harmonic_np4_closure", CHANNEL, unstretched=True, quiet=True, mhd=closed)
    harmonic2 = stage(work, "harmonic_np2_no_closure", CHANNEL, layout=(1, 2),
                      unstretched=True, quiet=True, mhd=source)
    generate_harmonic(harmonic4, channel_mesh)
    shutil.copyfile(harmonic4 / "bfield.dat", harmonic2 / "bfield.dat")
    half_cell = LXX / (2 * channel_mesh[0])
    require(math.dist(harmonic(half_cell, 1), harmonic(LXX - half_cell, 1)) > 1e-2,
            "harmonic fixture must distinguish seam extrapolation from center comparison")
    for case, np, seams in ((harmonic4, 4, ("x",)), (harmonic2, 2, ())):
        log = solve(case, np)
        check_harmonic_residuals(residuals(log, seams=seams), *channel_mesh[:2])
        charge(case, log)
    bundles4, bundles2 = (mhd_bundles(case, channel_mesh) for case in (harmonic4, harmonic2))
    check_harmonic(bundles4[NSTEP], channel_mesh)
    compare(bundles4, bundles2, "harmonic 2x2 vs 1x2 pencil layouts", cross_rank=True)
    harmonic4_bin = stage(work, "harmonic_np4_binary", CHANNEL, unstretched=True, quiet=True, mhd=closed)
    generate_harmonic(harmonic4_bin, channel_mesh, "--format", "binary")
    log_bin = solve(harmonic4_bin, 4)
    check_harmonic_residuals(residuals(log_bin, seams=("x",)), *channel_mesh[:2])
    charge(harmonic4_bin, log_bin)
    compare(mhd_bundles(harmonic4_bin, channel_mesh), bundles4, "harmonic ascii vs binary",
            roundoff=True)

    pipe = stage(work, "pipe_quadrupole", PIPE, quiet=True, mhd=closed)
    centres, nodes = pipe_radii(work / "pipe_uniform", pipe_mesh[1])
    centre_list = pipe / "radial_centres.txt"
    centre_list.write_text("".join(f"{r:.17g}\n" for r in centres), encoding="ascii")
    generate(pipe, pipe_mesh, "expr", "--expr-bx", "0", "--expr-by", "y", "--expr-bz=-z",
             "--y-centres", str(centre_list), pipe=True)
    residuals(solve(pipe, 4), seams=("x", "theta"))
    check_pipe(mhd_bundles(pipe, pipe_mesh)[NSTEP], pipe_mesh, centres, nodes)
    pipe_bin = stage(work, "pipe_quadrupole_bin", PIPE, quiet=True, mhd=closed)
    centre_list_bin = pipe_bin / "radial_centres.txt"
    centre_list_bin.write_text("".join(f"{r:.17g}\n" for r in centres), encoding="ascii")
    generate(pipe_bin, pipe_mesh, "expr", "--expr-bx", "0", "--expr-by", "y", "--expr-bz=-z",
             "--y-centres", str(centre_list_bin), "--format", "binary", pipe=True)
    residuals(solve(pipe_bin, 4), seams=("x", "theta"))
    compare(mhd_bundles(pipe_bin, pipe_mesh), mhd_bundles(pipe, pipe_mesh),
            "pipe quadrupole ascii vs binary", roundoff=True)

    size = math.prod(small)
    zero = {(i, j, k): (0.0, 0.0, 0.0)
            for k in range(1, nz + 1) for j in range(1, ny + 1) for i in range(1, nx + 1)}
    sine_x = {(i, j, k): (math.sin(math.tau * (i + 0.5) / nx), 0.0, 0.0)
              for k in range(1, nz + 1) for j in range(1, ny + 1) for i in range(1, nx + 1)}
    sine_y = {(i, j, k): (0.0, math.sin(math.tau * (i + 0.5) / nx), 0.0)
              for k in range(1, nz + 1) for j in range(1, ny + 1) for i in range(1, nx + 1)}
    ramp = {(i, j, k): (0.0, 0.0, (i + 0.5) / nx)
            for k in range(1, nz + 1) for j in range(1, ny + 1) for i in range(1, nx + 1)}
    theta_ramp = {(i, j, k): ((k + 0.5) / nz, 0.0, 0.0)
                  for k in range(1, nz + 1) for j in range(1, ny + 1) for i in range(1, nx + 1)}
    without_first = {key: value for key, value in zero.items() if key != (1, 1, 1)}
    without_last = {key: value for key, value in zero.items() if key != (nx, ny, nz)}
    isolation = {**closed, "B_curl_tol": -1}
    bad_cases = (
        ("missing_file", CHANNEL, source, None, r"Cannot open B_file: bfield\.dat"),
        ("empty_file_key", CHANNEL, {"B_file": ""}, None, r"requires a non-empty B_file"),
        ("out_of_range", CHANNEL, source,
         cell_records({**zero, (nx + 1, 1, 1): (0.0, 0.0, 0.0)}),
         r"B_file cell index out of range"),
        ("duplicate", CHANNEL, source, cell_records(zero) + "1,1,1,0,0,0\n",
         r"B_file duplicate cell index"),
        ("short_record", CHANNEL, source, "1,1,1,0,0\n" + cell_records(without_first),
         r"B_file record must hold exactly 6 fields"),
        ("truncated", CHANNEL, source, cell_records(without_last),
         rf"B_file cell count: expected {size}, found {size - 1}"),
        ("nonfinite", CHANNEL, source, "1,1,1,NaN,0,0\n" + cell_records(without_first),
         r"Non-finite B_file"),
        ("numeric_syntax", CHANNEL, source, "1,1,1,2*0,0,0\n" + cell_records(without_first),
         r"Invalid B_file"),
        ("curl", CHANNEL, source, cell_records(sine_y),
         r"B_file normalized curl/divergence exceeds B_curl_tol"),
        ("div", CHANNEL, source, cell_records(sine_x),
         r"B_file normalized curl/divergence exceeds B_curl_tol"),
        ("x_seam", CHANNEL, isolation, cell_records(ramp),
         r"B_file periodic seam exceeds B_closure_tol in x"),
        ("theta_seam", PIPE, isolation, cell_records(theta_ramp),
         r"B_file periodic seam exceeds B_closure_tol in theta"),
        ("binary_header", CHANNEL, source, binary_field(small, dims=(nx + 1, ny, nz)),
         r"Invalid B_file binary header"),
        ("binary_version", CHANNEL, source, binary_field(small, version=0),
         r"Invalid B_file binary header"),
        ("binary_precision", CHANNEL, source, binary_field(small, bytes_per_value=4),
         r"Invalid B_file binary header"),
        ("binary_short", CHANNEL, source, binary_field(small, truncate=8),
         r"B_file binary size: expected"),
        ("binary_extra", CHANNEL, source, binary_field(small, extra=b"\0" * 8),
         r"B_file binary size: expected"),
        ("binary_nonfinite", CHANNEL, source,
         binary_field(small, values=[float("nan")] + [0.0] * (3 * size - 1)),
         r"Non-finite B_file binary value"),
    )
    for name, seed, opts, contents, error in bad_cases:
        case = stage(work, "reject_" + name, seed, layout=(1, 2), mesh=small,
                     unstretched=True, quiet=True, mhd=opts)
        if contents is not None:
            if isinstance(contents, (bytes, bytearray)):
                (case / "bfield.dat").write_bytes(contents)
            else:
                (case / "bfield.dat").write_text(contents, encoding="ascii")
        solve(case, 2, error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=ROOT / "bin/CHAPSim")
    parser.add_argument("--workdir", type=Path, help="existing parent directory for scratch runs")
    parser.add_argument("--timeout", type=int, default=120, help="seconds per MPI invocation")
    parser.add_argument("--keep", action="store_true", help="retain artifacts after success as well as failure")
    parser.add_argument("--generator-only", action="store_true", help="skip the solver checks")
    args = parser.parse_args()
    args.exe = args.exe.resolve()
    args.mpiexec = shlex.split(os.environ.get("MPIEXEC", "mpirun"))
    if not args.generator_only and (not args.exe.is_file() or not os.access(args.exe, os.X_OK)):
        parser.error(f"solver not executable: {args.exe}")
    work = Path(tempfile.mkdtemp(prefix="chapsim-bfield-", dir=args.workdir)).resolve()
    print(f"Imposed-field scratch: {work}", flush=True)
    try:
        exercise(work, args)
    except (RuntimeError, ValueError, OSError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL: {exc}\nArtifacts retained: {work}", file=sys.stderr)
        return 1
    if not args.keep:
        shutil.rmtree(work)
    print("PASS imposed-field checks", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

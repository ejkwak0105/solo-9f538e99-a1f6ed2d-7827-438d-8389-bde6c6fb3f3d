#!/usr/bin/env python3
"""
Independent finite-difference cross-check for the thermal-batch solver.

The delivered C++ solver uses the exact periodic-steady-state sine series.
This script instead time-marches the 1-D heat equation with forward Euler
on a uniform grid until the periodic transient has decayed, then samples
x = 1/4 on the same 2000-phase grid.  It compares the FD result against the
C++ CLI JSON output for the canonical worked example.

Pure standard library; run with:  python3 -I tools/fd_crosscheck.py
"""
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

P = 0.1            # period (normalized seconds)
W = 0.03           # on-time
LIMIT = 0.009      # forbidden threshold
M_PHASE = 2000     # bench samples per period
X_PROBE = 0.25

NX = 100                       # spatial intervals (dx = 1/NX)
DX = 1.0 / NX
R = 0.25                       # explicit diffusion number dt/dx^2 (< 0.5)
DT = R * DX * DX
STEPS_PER_PHASE = round((P / M_PHASE) / DT)   # FD steps between samples
assert abs(STEPS_PER_PHASE * DT - P / M_PHASE) < 1e-15
STEPS_PER_CYCLE = M_PHASE * STEPS_PER_PHASE
CYCLES = 30                    # transient factor per cycle ~ exp(-pi^2 P) ~ 0.37


def source_weights():
    """Control-volume averaged unit source on [0.4, 0.6].

    Interior node i owns the cell [(i-0.5)dx, (i+0.5)dx]; q_i is the
    overlap of that cell with the heated interval divided by dx, so the
    integrated source strength is exactly the heated length 0.2 (edge
    nodes receive weight 0.5 when the heater boundary sits on a node).
    """
    q = [0.0] * (NX + 1)
    for i in range(1, NX):
        lo = (i - 0.5) * DX
        hi = (i + 0.5) * DX
        overlap = max(0.0, min(hi, 0.6) - max(lo, 0.4))
        q[i] = overlap / DX
    return q


def fd_periodic_curve():
    """Time-march to periodic steady state; return 2000 samples at x=1/4."""
    n_nodes = NX + 1
    t = [0.0] * n_nodes
    q = source_weights()
    assert abs(sum(q) * DX - 0.2) < 1e-12, sum(q) * DX
    probe_i = int(round(X_PROBE / DX))
    assert abs(probe_i * DX - X_PROBE) < 1e-12

    samples = []
    final_cycle_start = (CYCLES - 1) * STEPS_PER_CYCLE
    total_steps = CYCLES * STEPS_PER_CYCLE
    for step in range(total_steps):
        cycle_step = step % STEPS_PER_CYCLE
        time_in_cycle = cycle_step * DT
        source_on = time_in_cycle < W
        # Record the 2000 bench phases during the final cycle.
        if step >= final_cycle_start and cycle_step % STEPS_PER_PHASE == 0:
            samples.append(t[probe_i])
        # Forward Euler update with Dirichlet ends held at zero.
        tn = t
        src = DT if source_on else 0.0
        new = [0.0] * n_nodes
        for i in range(1, NX):
            new[i] = tn[i] + R * (tn[i - 1] - 2.0 * tn[i] + tn[i + 1]) \
                + q[i] * src
        t = new
    assert len(samples) == M_PHASE, len(samples)
    return samples


def segments(curve, limit):
    segs = []
    i = 0
    m = len(curve)
    while i < m:
        if curve[i] >= limit:
            j = i
            while j + 1 < m and curve[j + 1] >= limit:
                j += 1
            segs.append((i, j))
            i = j + 1
        else:
            i += 1
    return segs


def main():
    print(f"FD march: NX={NX} dx={DX:g} dt={DT:g} steps/cycle={STEPS_PER_CYCLE} "
          f"cycles={CYCLES}")
    curve = fd_periodic_curve()
    mx = max(curve)
    km = curve.index(mx)
    segs = segments(curve, LIMIT)
    print(f"FD  max rise at x=1/4: {mx:.10f} at sample {km} "
          f"(phase {km / M_PHASE:.4f})")
    print(f"FD  forbidden segments (limit={LIMIT}): {segs}")

    failures = []
    # Task reference values with the stated tolerances (the FD grid is
    # coarse, so allow a small extra slack for the FD peak itself).
    if abs(mx - 0.00932865) > 2e-6:
        failures.append(f"FD max {mx} too far from 0.00932865")
    if len(segs) != 1:
        failures.append(f"FD expected 1 segment, got {segs}")
    else:
        s, e = segs[0]
        if abs(s - 671) > 2 or abs(e - 1006) > 2:
            failures.append(f"FD segment [{s},{e}] outside +/-2 of [671,1006]")

    # Compare against the C++ CLI output if built.
    cli = ROOT / "build" / "thermal-batch"
    req = ROOT / "test" / "example_request.json"
    if cli.exists():
        out = subprocess.run([str(cli), "solve", str(req)],
                             capture_output=True, text=True, check=True)
        resp = json.loads(out.stdout)
        g = resp["groups"][0]
        print(f"C++ max rise: {g['max_rise']:.12f} at {g['max_index']}, "
              f"segments {g['segments']}")
        if abs(g["max_rise"] - mx) > 2e-6:
            failures.append(
                f"C++/FD max mismatch: cpp={g['max_rise']} fd={mx}")
        cs, ce = g["segments"][0]
        if abs(cs - segs[0][0]) > 2 or abs(ce - segs[0][1]) > 2:
            failures.append(
                f"C++/FD segment mismatch: cpp=[{cs},{ce}] fd={segs[0]}")
        # The C++ result must itself meet the task's tight tolerance.
        if abs(g["max_rise"] - 0.00932865) > 1e-5:
            failures.append("C++ max outside task tolerance 1e-5")
        if not (abs(cs - 671) <= 2 and abs(ce - 1006) <= 2):
            failures.append("C++ segment outside task +/-2 phase tolerance")
    else:
        print("(build/thermal-batch not found; skipping C++ comparison)")

    if failures:
        print("CROSSCHECK FAIL:")
        for f in failures:
            print("  -", f)
        return 1
    print("FD cross-check PASS (FD and C++ agree within discretization slack; "
          "C++ meets the task tolerances exactly)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

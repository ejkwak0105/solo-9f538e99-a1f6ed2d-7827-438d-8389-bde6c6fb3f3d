#!/usr/bin/env python3
"""
Independent spectral cross-check for the thermal-expansion correction API.

The C++ correction core evaluates the same periodic-steady-state sine
series as the batch solver and adds the gauge spatial integral.  This script
re-implements the unit-strength field independently (pure standard library),
checks the task's canonical numeric contract

    P=0.1, w=0.03, full-strip gauge [0,1], all 2000 readings zero,
    no temperature records, S in [0.8, 1.2]
        => mechanical PP range [0.00361490, 0.00542235]  (|err| <= 1e-7)

and, when the built CLI and fixtures are present, cross-checks the
`thermal-batch correct` JSON output on the canonical and conflict fixtures.

Run with:  python3 -I tools/correction_crosscheck.py
"""
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

P = 0.1
W = 0.03
M = 2000
S_LO, S_HI = 0.8, 1.2
TASK_LOW = 0.00361490
TASK_HIGH = 0.00542235
TOL = 1e-7


def unit_full_strip_integral_pp(n_modes=2000):
    """Peak-to-peak of E_th[k] = int_0^1 T_1(x,t_k) dx on the phase grid."""
    pi = math.pi
    delta = P / M
    kon = min(int(math.floor(W / delta)), M - 1)
    integral = [0.0] * M
    for n in range(1, n_modes + 1, 2):  # even modes vanish
        nd = float(n)
        lam = (nd * pi) ** 2
        qn = (4.0 * math.sin(nd * pi / 2.0) *
              math.sin(nd * pi / 10.0) / (nd * pi))
        ql = qn / lam
        ew = math.exp(-lam * W)
        ep = math.exp(-lam * P)
        a_n = ql * math.exp(-lam * (P - W)) * (1.0 - ew) / (1.0 - ep)
        r = math.exp(-lam * delta)
        c_int = 2.0 / (nd * pi)  # int_0^1 sin(n*pi*x) dx for odd n
        e = 1.0
        for k in range(kon + 1):
            integral[k] += c_int * (ql + (a_n - ql) * e)
            e *= r
        aw = ew * a_n + ql * (1.0 - ew)
        k0 = kon + 1
        if k0 < M:
            g = math.exp(-lam * max(0.0, k0 * delta - W))
            for k in range(k0, M):
                integral[k] += c_int * g * aw
                g *= r
    return max(integral) - min(integral)


def main():
    failures = []
    pp_i = unit_full_strip_integral_pp()
    lo = S_LO * pp_i
    hi = S_HI * pp_i
    print(f"independent spectral PP(I_full) = {pp_i:.15f}")
    print(f"  canonical min = 0.8*PP = {lo:.12f}  (task {TASK_LOW}, "
          f"err {abs(lo - TASK_LOW):.2e})")
    print(f"  canonical max = 1.2*PP = {hi:.12f}  (task {TASK_HIGH}, "
          f"err {abs(hi - TASK_HIGH):.2e})")
    if abs(lo - TASK_LOW) > TOL:
        failures.append(f"canonical low {lo} outside {TASK_LOW}+-{TOL}")
    if abs(hi - TASK_HIGH) > TOL:
        failures.append(f"canonical high {hi} outside {TASK_HIGH}+-{TOL}")
    # The stated endpoints are exactly the 0.8/1.2 scaling of one PP_I.
    if abs(hi / lo - 1.5) > 1e-12:
        failures.append("target endpoints must be in ratio 1.2/0.8 = 1.5")

    cli = ROOT / "build" / "thermal-batch"
    canon = ROOT / "test" / "correction_canonical.json"
    conflict = ROOT / "test" / "correction_conflict.json"
    if cli.exists() and canon.exists():
        out = subprocess.run([str(cli), "correct", str(canon)],
                             capture_output=True, text=True, check=True)
        resp = json.loads(out.stdout)
        if not resp.get("ok"):
            failures.append(f"CLI canonical response not ok: {resp}")
        seg = resp["segments"][0]
        print(f"C++ CLI canonical: pp_min={seg['pp_min']:.12f} "
              f"pp_max={seg['pp_max']:.12f}")
        if abs(seg["pp_min"] - lo) > 1e-9:
            failures.append(
                f"C++ pp_min {seg['pp_min']} != python {lo}")
        if abs(seg["pp_max"] - hi) > 1e-9:
            failures.append(
                f"C++ pp_max {seg['pp_max']} != python {hi}")
        if abs(seg["pp_min"] - TASK_LOW) > TOL or \
           abs(seg["pp_max"] - TASK_HIGH) > TOL:
            failures.append("C++ canonical endpoints violate the 1e-7 task "
                            "tolerance")
        # Full 2000-zero fixture must carry exactly 2000 readings.
        req = json.loads(canon.read_text())
        if len(req["segments"][0]["readings"]) != M:
            failures.append("canonical fixture does not have 2000 readings")
    else:
        print("(build/thermal-batch or canonical fixture missing; skipping "
              "CLI comparison)")

    if cli.exists() and conflict.exists():
        out = subprocess.run([str(cli), "correct", str(conflict)],
                             capture_output=True, text=True)
        resp = json.loads(out.stdout)
        if resp.get("ok") or resp.get("code") != "temperature_conflict":
            failures.append(f"conflict fixture not reported as contradiction: "
                            f"{resp.get('code')}")
        else:
            print("conflict fixture -> temperature_conflict as expected")

    if failures:
        print("CORRECTION CROSSCHECK FAIL:")
        for f in failures:
            print("  -", f)
        return 1
    print("CORRECTION CROSSCHECK PASS: canonical range meets the 1e-7 "
          "contract and agrees with the independent spectral model")
    return 0


if __name__ == "__main__":
    sys.exit(main())

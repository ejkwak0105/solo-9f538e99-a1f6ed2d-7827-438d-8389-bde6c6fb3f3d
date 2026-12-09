#!/usr/bin/env bash
# Host-side end-to-end verification of the thermal-expansion correction API.
# Builds the project if needed, runs the correction unit tests and the
# independent Python cross-check, then asserts the task's canonical numeric
# contract through the CLI and checks the contradiction path plus the C++/C
# linkage examples.
#
# Usage: scripts/verify_correction.sh
set -euo pipefail
cd "$(dirname "$0")/.."

if [[ ! -x build/thermal-batch || ! -x build/test_correction ]]; then
  make all
fi

echo "== correction unit tests (87 checks) =="
./build/test_correction | tail -3

echo "== independent spectral cross-check =="
python3 -I tools/correction_crosscheck.py

echo "== canonical case via CLI =="
./build/thermal-batch correct test/correction_canonical.json > /tmp/corr_canon_resp.json
python3 -I - <<'PY'
import json
r = json.load(open('/tmp/corr_canon_resp.json'))
assert r.get('ok') is True, r
s = r['segments'][0]
lo, hi = s['pp_min'], s['pp_max']
print(f"pp_min={lo:.12f} pp_max={hi:.12f}")
assert abs(lo - 0.00361490) <= 1e-7, lo
assert abs(hi - 0.00542235) <= 1e-7, hi
assert lo < hi
assert abs(s['strength_at_min'] - 0.8) < 1e-12
assert abs(s['strength_at_max'] - 1.2) < 1e-12
print("VERIFY CORRECTION CANONICAL PASS: [0.00361490, 0.00542235] within 1e-7")
PY

echo "== temperature contradiction via CLI =="
set +e
./build/thermal-batch correct test/correction_conflict.json > /tmp/corr_conflict_resp.json
conf_rc=$?
set -e
python3 -I - <<'PY'
import json
r = json.load(open('/tmp/corr_conflict_resp.json'))
assert r.get('ok') is False and r.get('contradiction') is True, r
assert r.get('code') == 'temperature_conflict', r
assert r.get('segments') == [], r
print("VERIFY CONTRADICTION PASS:", r['error'][:120], "...")
PY
echo "CLI exit code for domain contradiction: $conf_rc (0 = reported result)"

echo "== rich self-consistent example vs Python oracle =="
./build/thermal-batch correct test/correction_example.json > /tmp/corr_ex_resp.json
python3 -I - <<'PY'
import json
r = json.load(open('/tmp/corr_ex_resp.json'))
assert r['ok'] is True, r
assert len(r['segments']) == 2
ref = [(0.003113821203, 0.003292507166), (0.005911006228, 0.006087226289)]
for s, (lo, hi) in zip(r['segments'], ref):
    assert abs(s['pp_min'] - lo) < 2e-9, (s['pp_min'], lo)
    assert abs(s['pp_max'] - hi) < 2e-9, (s['pp_max'], hi)
    print(f"segment {s['index']}: {s['pp_min']:.12f} .. {s['pp_max']:.12f} matches oracle")
print("VERIFY RICH EXAMPLE PASS")
PY

echo "== C++ and C linkage examples =="
make build/correction_example build/correction_c_link >/dev/null
./build/correction_example | grep -E "PP min|PP max|task check"
./build/correction_c_link | grep -E "segment 0|errors vs"

echo "== 32-segment CPU budget via selftest =="
./build/thermal-batch selftest | grep -E "32-segment correction"

echo "ALL CORRECTION VERIFICATIONS PASSED"

#!/usr/bin/env bash
# Host-side end-to-end verification of the delivered solver + CLI.
# Builds the project if needed, runs the built-in self-test, and checks the
# worked example from the task statement with the stated tolerances.
#
# Usage: scripts/verify_example.sh
set -euo pipefail
cd "$(dirname "$0")/.."

if [[ ! -x build/thermal-batch ]]; then
  make all
fi

echo "== built-in self-test =="
./build/thermal-batch selftest

echo "== canonical example via CLI =="
./build/thermal-batch solve test/example_request.json > /tmp/thermal_example_resp.json

python3 -I - <<'PY'
import json, sys
r = json.load(open('/tmp/thermal_example_resp.json'))
assert r.get('ok') is True, r
g = r['groups'][0]
peak = g['max_rise']
segs = g['segments']
print(f"max_rise={peak:.12f} at sample {g['max_index']}")
print(f"segments={segs}")
assert abs(peak - 0.00932865) <= 1e-5, peak
assert len(segs) == 1, segs
s, e = segs[0]
assert abs(s - 671) <= 2 and abs(e - 1006) <= 2, segs
assert g['max_index'] == 809 or abs(g['max_index'] - 809) <= 0
print("VERIFY EXAMPLE PASS: peak within 1e-5 of 0.00932865; "
      "segment [671,1006] within +/-2 phases")
PY

echo "== 32-group CPU budget =="
./build/thermal-batch bench 32

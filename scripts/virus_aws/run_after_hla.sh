#!/usr/bin/env bash
# Queue the full-depth virus scan behind the HLA run on the same instance.
# Waits until ~/hla_aws has finished its full run, verifies the five controls, then scans every cell line.
cd "$(dirname "$0")"
echo "waiting for the HLA run to finish  $(date -u)"
while pgrep -f hla_run.py >/dev/null || pgrep -f "hla_aws.*setup_and_run" >/dev/null || ! grep -q "== finished" ~/hla_aws/run.log 2>/dev/null; do sleep 120; done
echo "HLA run is over, starting the virus scan  $(date -u)"
bash setup_and_run.sh verify 2>&1 | tee verify.log
grep -q "VERIFIED" verify.log || { echo "== VERIFY DID NOT PASS - virus scan NOT started =="; exit 1; }
W=$(nproc)
python3 virus_scan.py lines_all.json counts_all.json --workers "$W" --sample-mb 0
python3 virus_scan.py lines_extra.json counts_extra_all.json --workers "$W" --sample-mb 0
tar czf virus_results.tar.gz counts_all.json counts_extra_all.json
echo "== virus scan finished  $(date -u) =="

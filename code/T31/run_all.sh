#!/bin/sh
# Run every T31 script ONE AT A TIME and rewrite expected_output/ (about 80 s in total).
cd "$(dirname "$0")"
mkdir -p expected_output
for s in printed_inputs printed_targets derived check_identities check_engine check_rows check_variants \
         check_numeric_rows check_captions corrected_inputs check_corrected_inputs check_corrected \
         check_tails check_pairing check_corrected_numeric; do
  echo "== $s.py"
  python3 "$s.py" > "expected_output/$s.txt" 2>&1 || echo "   FAILED: $s.py"
done
echo "== derived.py corrected"
python3 derived.py corrected > expected_output/derived_corrected.txt 2>&1 || echo "   FAILED: derived.py corrected"

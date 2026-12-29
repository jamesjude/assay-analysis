#!/usr/bin/env bash
# Measure the expected target–donor junction in three biological replicates.
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
for tool in python3 minimap2 diff; do
    command -v "$tool" >/dev/null || { echo "Missing $tool. See README.md." >&2; exit 1; }
done
a=demo/inputs/amplicon
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir -p demo/output
out=$(mktemp -d demo/output/run.XXXXXXXX)
echo "Results: $out"
samples=(RS26B-S006 RS26B-S003 RS26B-S016)

for id in "${samples[@]}"; do
    echo "Processing $id"
    python3 demo/filter_amplicons.py "$a/$id.fastq.gz" "$a/classes.fa" \
        > "$work/$id.fastq" 2> "$work/filter.log" || { cat "$work/filter.log" >&2; exit 1; }
    python3 01_amplicon_quant.py competitive "$work/$id.fastq" "$a/classes.fa" \
        --max-softclip 49 --indel-window 51:82 --min-deletion-count 2 \
        > "$out/$id.json" 2> "$work/align.log" || { cat "$work/align.log" >&2; exit 1; }
done

python3 - "$a" "$work" "$out" "${samples[@]}" <<'PY'
import gzip
import json
import statistics
import sys
from pathlib import Path

inputs, work, out = map(Path, sys.argv[1:4])
rates = []
lines = ["replicate\tsample\tinput_reads\tspanning\teligible\texpected_junction\tediting_percent"]
for rep, sample in enumerate(sys.argv[4:], 1):
    with gzip.open(inputs / f"{sample}.fastq.gz", "rb") as raw:
        n = sum(1 for _ in raw) // 4
    with (work / f"{sample}.fastq").open("rb") as filtered:
        spanning = sum(1 for _ in filtered) // 4
    result = json.loads((out / f"{sample}.json").read_text())
    eligible = result["eligible"]
    junction = result["by_reference"]["Product_ref_j60"]
    if not (0 < eligible <= spanning <= n and sum(result["raw_by_reference"].values()) == spanning
            and result["unedited"] + result["product"] + result["deletion"] == eligible
            and 0 <= junction <= result["product"]):
        sys.exit(f"{sample}: inconsistent read counts")
    rate = 100 * junction / eligible
    rates.append(rate)
    lines.append(f"{rep}\t{sample}\t{n}\t{spanning}\t{eligible}\t{junction}\t{rate:.9f}")

mean = statistics.mean(rates)
(out / "replicates.tsv").write_text("\n".join(lines) + "\n")
(out / "mean.tsv").write_text(f"replicates\tmean_editing_percent\n{len(rates)}\t{mean:.9f}\n")
print("\n".join(lines))
print(f"Mean editing percentage: {mean:.9f}%")
PY

diff -r demo/expected_output "$out"
echo "PASS: all 5 files match demo/expected_output"

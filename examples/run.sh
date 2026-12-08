#!/bin/bash
# A runnable example on the synthetic panel of the answer key (900 variants, 120 people):
# one clumping and one LD matrix with PLINK's command line, and two traits in one run.
# Compares what is written with examples/expected, which is PLINK 1.9 v1.90b7.2's own output.
#   ./examples/run.sh [path/to/plink_fast]
set -euo pipefail
cd "$(dirname "$0")/.."
P=${1:-target/release/plink_fast}; [ -x "$P" ] || P=bin/plink_fast
P=$(cd "$(dirname "$P")" && pwd)/$(basename "$P")
cd tests/key; O=../../examples/out; rm -rf "$O"; mkdir -p "$O"
"$P" --bfile panel/panel --clump inputs/all.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --out "$O/clump" 2> /dev/null
"$P" --bfile panel/panel --extract inputs/x_block.txt --r square --keep-allele-order --out "$O/ld" 2> /dev/null
{ printf 'id\trsid\tpval\n'; awk 'NR>1 {print "subset\t" $1 "\t" $2}' inputs/subset.txt; awk 'NR>1 {print "ties\t" $1 "\t" $2}' inputs/ties.txt; } > "$O/traits.tsv"
"$P" clump --bfile panel/panel --in "$O/traits.tsv" --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --plink-files "$O/traits" --out "$O/traits" 2> /dev/null
cd ../../examples
cmp out/clump.clumped expected/clump.clumped
cmp out/ld.ld expected/ld.ld
cmp out/traits/subset.clumped expected/subset.clumped
cmp out/traits/ties.clumped expected/ties.clumped
echo "example: 4 files, each PLINK's byte for byte: ok ($(wc -l < out/traits.clumped.tsv) lines in out/traits.clumped.tsv)"

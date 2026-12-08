#!/bin/bash
# The answer key of the program (tests/key/expected), made by PLINK 1.9 itself, the pinned
# build v1.90b7.2 64-bit (11 Dec 2023). Run from the repository root:
#   PLINK=/path/to/plink bash validation/key/make_key.sh
# For every line of tests/key/cases.tsv, PLINK is run in tests/key on the synthetic panel
# with --out out/<name>, on one thread. Kept: its exit status, its .clumped or .ld file, and
# its log without the lines that depend on the machine, the clock or a pass over all
# genotypes (see `keep` below). Nothing in tests/key/expected is edited by hand.
set -uo pipefail
P=${PLINK:-plink}
$P --version | grep -q "v1.90b7.2 64-bit" || { echo "not the pinned PLINK: $($P --version)" >&2; exit 1; }
P=$(command -v "$P"); case "$P" in /*) ;; *) P=$PWD/$P;; esac
cd tests/key; rm -rf expected; mkdir -p expected
W=$(mktemp -d); trap 'rm -rf "$W"; rm -f out' EXIT; rm -rf out; ln -s "$W" out
keep () {   # the lines of a PLINK log that the port produces: after the list of options,
            # without what depends on the machine, the clock or a pass over all genotypes
  awk 'body && NF {print} /^Options in effect:/ {opts=1} opts && !NF {body=1}' "$1" | grep -v -e '^Hostname:' \
    -e '^Working directory:' -e '^Start time:' -e '^Random number seed:' -e 'RAM detected' \
    -e '^Ambiguous sex IDs written' -e '^Using .*thread' -e '^Calculating allele frequencies' \
    -e '^Total genotyping rate' -e '^Note: No phenotypes present' -e '^End time' || true
}
tail -n +2 cases.tsv | while IFS=$'\t' read -r name args; do
  $P --bfile panel/panel $args --threads 1 --out out/$name > /dev/null 2>&1; st=$?
  echo $st > expected/$name.status
  keep out/$name.log > expected/$name.log
  for e in clumped ld; do [ -f out/$name.$e ] && cp out/$name.$e expected/$name.$e; done
done
ls expected | wc -l

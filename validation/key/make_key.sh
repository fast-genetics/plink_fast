#!/bin/bash
# The answer key of the program (tests/key/expected), made by PLINK 1.9 itself, the pinned
# build v1.90b7.2 64-bit (11 Dec 2023). Run from the repository root:
#   PLINK=/path/to/plink bash validation/key/make_key.sh
# For every line of tests/key/cases.tsv, PLINK is run in tests/key with --out out/<name>, on
# one thread: on the synthetic panel (--bfile panel/panel) followed by the line's options, or,
# when the line starts with "!", with the rest of the line as its whole command line. Kept:
# its exit status, every file it wrote (.clumped, .ld and so on; not the .nosex file), and its log without the lines the port does not
# produce (see `keep` below); where PLINK stops before it opens a log, what it wrote to
# standard error. Nothing in tests/key/expected is edited by hand.
set -uo pipefail
P=${PLINK:-plink}
$P --version | grep -q "v1.90b7.2 64-bit" || { echo "not the pinned PLINK: $($P --version)" >&2; exit 1; }
P=$(command -v "$P"); case "$P" in /*) ;; *) P=$PWD/$P;; esac
cd tests/key; rm -rf expected; mkdir -p expected
W=$(mktemp -d); trap 'rm -rf "$W"; rm -f out' EXIT; rm -rf out; ln -s "$W" out
keep () {   # the lines of a PLINK log that the port produces: after the list of options,
            # without what depends on the machine or the clock, and without the lines of
            # steps the port does not make: the .nosex file, a pass over all genotypes for
            # the allele frequencies and the genotyping rate, and the reading of phenotypes
            # ("Among remaining phenotypes ..." can be wrapped onto a second line)
  awk 'body && NF {print} /^Options in effect:/ {opts=1} opts && !NF {body=1}' "$1" \
    | awk 'skip {skip=0; next} /^Among remaining phenotypes/ {if ($0 !~ /(controls\.|missing\.\))$/) skip=1; next} {print}' \
    | grep -v -e '^Hostname:' \
    -e '^Working directory:' -e '^Start time:' -e '^Random number seed:' -e 'RAM detected' \
    -e '^Ambiguous sex IDs written' -e '^Using .*thread' -e '^Calculating allele frequencies' \
    -e '^Total genotyping rate' -e '^Note: No phenotypes present' -e '^End time' \
    -e ' phenotype values* loaded from \.fam\.$' -e '^Phenotype data is quantitative\.$' || true
}
tail -n +2 cases.tsv | while IFS=$'\t' read -r name args; do
  case "$args" in '! '*) line=${args#! };; *) line="--bfile panel/panel $args";; esac
  case " $line " in *' --threads '*|*' --threads') ;; *) line="$line --threads 1";; esac
  $P $line --out out/$name > /dev/null 2> out/$name.stderr; st=$?
  echo $st > expected/$name.status
  if [ -f out/$name.log ]; then keep out/$name.log > expected/$name.log; else cp out/$name.stderr expected/$name.stderr; fi
  # every file PLINK wrote for the case, whatever its extension (.clumped, .ld, .prune.in ...)
  for f in out/$name.*; do
    case "$f" in *.log|*.stderr|*.nosex|"out/$name.*") continue;; esac
    cp "$f" expected/
  done
done
ls expected | wc -l

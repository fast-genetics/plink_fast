#!/bin/bash
# The answer key of the plink2 LD command of the program (tests/key2/expected), made by
# plink2 itself, the pinned build 2.0.0-b.1.4 (bioconda plink2=2.0.0b1.post4=hea6131b_0,
# x86-64; the recipe with its checksums is container/original/plink2_original.def).
# Run from the repository root, after validation/plink2/make_cmd_inputs.py:
#   PLINK2=/path/to/plink2 bash validation/plink2/make_cmd_key.sh
# For every line of tests/key2/cases.tsv and cases_regions.tsv, plink2 is run in tests/key2
# with the line's arguments and --out out/<name>. Kept: its exit status, every file it wrote
# but the log (the matrix and the names of its variants), and, where it stops, what it wrote
# to standard error (<name>.stderr: its message, for the record; the program has its own
# wording). plink2's log is not kept: it holds the machine, the clock and a random seed.
# The column `port` of a case says what the program does with it: `same` (plink2's exit
# status and files) or `refused` (the program stops with status 2 and says why, whatever
# plink2 does; only plink2's status and message are kept for such a case).
# Set THREADS=n to make the key with another number of threads (default 1): the files must
# come out the same. Nothing in tests/key2/expected is edited by hand.
set -uo pipefail
P=${PLINK2:-plink2}
$P --version | grep -q "v2.0.0-b.1.4" || { echo "not the pinned plink2: $($P --version)" >&2; exit 1; }
P=$(command -v "$P"); case "$P" in /*) ;; *) P=$PWD/$P;; esac
T=${THREADS:-1}
cd tests/key2; rm -rf expected; mkdir -p expected
W=$(mktemp -d); trap 'rm -rf "$W"; rm -f out' EXIT; rm -rf out; ln -s "$W" out
for list in cases.tsv cases_regions.tsv; do
  tail -n +2 $list | while IFS=$'\t' read -r name port args; do
    case " $args " in *' --threads '*) line="$args";; *) line="$args --threads $T";; esac
    $P $line --out out/$name > /dev/null 2> out/$name.stderr; st=$?
    echo $st > expected/$name.status
    [ $st -ne 0 ] && cp out/$name.stderr expected/$name.stderr
    [ "$port" = refused ] && continue      # what plink2 writes for a case the program refuses is not kept
    for f in out/$name.*; do
      case "$f" in *.log|*.stderr|"out/$name.*") continue;; esac
      cp "$f" expected/
    done
  done
done
ls expected | wc -l

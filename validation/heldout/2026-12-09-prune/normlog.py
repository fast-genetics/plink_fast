"""The part of PLINK's log that plink_fast's AGENTS.md says it reproduces, made comparable.

AGENTS.md ("Using it"): the log is PLINK's log from the line after its list of options on,
without the lines that depend on the machine or the clock and without the lines of steps
plink_fast does not make (the .nosex file, the pass over all genotypes for allele
frequencies and the genotyping rate, the reading of phenotypes). Fixed here before the
verdict run, from that wording:

* everything up to the end of the block "Options in effect:" (its lines start with two
  spaces) is dropped;
* machine and clock: Hostname, Working directory, Start time, End time, Random number seed,
  "MB RAM detected", "Using ... thread";
* steps not made: "Ambiguous sex IDs written to", "Calculating allele frequencies",
  "Total genotyping rate", any line with the word "phenotype", and the warnings of the
  frequency pass ("het. haploid genotypes present", "nonmale Y chromosome genotype");
* empty lines are dropped (PLINK writes them around the machine lines; they carry nothing).

The same function is applied to the original's log and to the port's.
"""
import re

DROP = [
    r"^Hostname:", r"^Working directory:", r"^Start time:", r"^End time:", r"^Random number seed:",
    r"MB RAM detected", r"^Using (up to )?\d+ threads?",
    r"^Ambiguous sex IDs? written to", r"^Calculating allele frequencies", r"^Total genotyping rate",
    r"(?i)phenotype", r"het\. haploid genotypes? present", r"(?i)nonmale Y chromosome genotype",
]

def normalise_log(text):
    lines = text.split("\n")
    # drop the header and the options block, where there is one
    for i, l in enumerate(lines):
        if l.startswith("Options in effect:"):
            j = i + 1
            while j < len(lines) and lines[j].startswith("  "):
                j += 1
            lines = lines[j:]
            break
    else:
        if lines and lines[0].startswith("PLINK v"):
            lines = lines[1:]
    out = []
    for l in lines:
        if not l.strip():
            continue
        if any(re.search(p, l) for p in DROP):
            continue
        out.append(l)
    return "\n".join(out) + ("\n" if out else "")

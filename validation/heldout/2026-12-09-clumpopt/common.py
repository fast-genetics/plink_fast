"""Shared by run_orig.py, run_port.py and compare.py."""
import hashlib, os, re, shutil, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

# The log rule, written from plink_fast's AGENTS.md before the port was run on the set:
# PLINK's log from the line after its list of options on, without the lines that depend on
# the machine or the clock and without the lines of steps plink_fast does not make (the
# .nosex file, the pass over all genotypes for allele frequencies and the genotyping rate,
# the reading of phenotypes). Blank lines at the start and the end are dropped. The same
# filter is applied to both logs ("filtered"); in addition the port's raw log is compared
# with the filtered PLINK log ("strict"), which is reported but is not the verdict.
DROP = [
    re.compile(r"^Hostname: "), re.compile(r"^Working directory: "), re.compile(r"^Start time: "),
    re.compile(r"^End time: "), re.compile(r"^Random number seed: "),
    re.compile(r"^\d+ MB RAM detected; reserving \d+ MB for main workspace\.$"),
    re.compile(r"^Using (up to )?\d+ threads?"), re.compile(r"^Ambiguous sex IDs written to "),
    re.compile(r"^Calculating allele frequencies\.\.\. done\.$"),
    re.compile(r"^Total genotyping rate "), re.compile(r"^Note: No phenotypes present\.$"),
    re.compile(r"phenotype values? (loaded|present)"),
]

def filter_log(text):
    lines = text.split("\n")
    if "Options in effect:" in lines:
        i = lines.index("Options in effect:")
        j = i + 1
        while j < len(lines) and lines[j] != "":
            j += 1
        lines = lines[j + 1:]
    lines = [l for l in lines if not any(p.search(l) for p in DROP)]
    while lines and lines[0] == "":
        lines.pop(0)
    while lines and lines[-1] == "":
        lines.pop()
    return "\n".join(lines) + "\n" if lines else ""

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()

def read_calls():
    calls = []
    with open(os.path.join(HERE, "calls.tsv")) as f:
        next(f)
        for l in f:
            name, kind, args = l.rstrip("\n").split("\t")
            calls.append((name, kind, args.split()))
    return calls

def fresh(dirpath):
    if os.path.exists(dirpath):
        shutil.rmtree(dirpath)
    os.makedirs(dirpath)
    os.symlink(DATA, os.path.join(dirpath, "d"))

def run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=600)
    return r.returncode, r.stdout, r.stderr

def multi_parse(args):
    """The arguments of a 'multi' call: bfile, table, column names, thresholds (in order)."""
    o = {"id": "id", "snp": "rsid", "p": "pval", "thr": []}
    k = 0
    while k < len(args):
        a = args[k]
        if a == "--bfile": o["bfile"] = args[k + 1]; k += 2
        elif a == "--in": o["in"] = args[k + 1]; k += 2
        elif a == "--id-col": o["id"] = args[k + 1]; k += 2
        elif a == "--snp-col": o["snp"] = args[k + 1]; k += 2
        elif a == "--p-col": o["p"] = args[k + 1]; k += 2
        elif a == "--plink-files": o["pf"] = args[k + 1]; k += 2
        elif a in ("--clump-p1", "--clump-p2", "--clump-r2", "--clump-kb"):
            o["thr"] += [a, args[k + 1]]; k += 2
        else:
            raise SystemExit(f"unknown argument {a}")
    return o

def traits_of(table, o):
    """Traits in the order of their first row, each with its (snp, p) rows as written."""
    order, rows = [], {}
    with open(table) as f:
        head = f.readline().rstrip("\n").split("\t")
        i, s, p = head.index(o["id"]), head.index(o["snp"]), head.index(o["p"])
        for l in f:
            r = l.rstrip("\n").split("\t")
            if r[i] not in rows:
                order.append(r[i]); rows[r[i]] = []
            rows[r[i]].append((r[s], r[p]))
    return order, rows

"""Shared by run_original.py and run_port.py: reading calls.tsv and the region tables."""
import hashlib, os, subprocess

MAT = ".unphased.vcor1.bin"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def calls(path="calls.tsv"):
    out = []
    with open(path) as f:
        next(f)
        for l in f:
            cid, kind, args = l.rstrip("\n").split("\t")
            out.append((cid, kind, args.split(" ")))
    return out


def expand(args, data, eur):
    return [a.replace("{D}", data).replace("{EUR}", eur) for a in args]


def regions(path):
    """Rows of a region table as plink2 single runs would see them: (id, chr, start, end)."""
    lines = open(path).read().split("\n")
    hdr = lines[0].split("\t")
    rows = []
    for l in lines[1:]:
        if not l:
            continue
        f = l.split("\t")
        if len(f) < len(hdr):
            return None
        d = dict(zip(hdr, f))
        if not all(k in d for k in ("region_id", "chr", "start", "end")):
            return None
        rows.append((d["region_id"], d["chr"], d["start"], d["end"]))
    return rows


def ld_parts(args):
    """From an `ld` call: the --bfile, --regions, --maf and --extract arguments."""
    bfile = regions_ = None
    maf, ext = None, []
    i = 1
    while i < len(args):
        a = args[i]
        if a == "--bfile":
            bfile = args[i + 1]; i += 2
        elif a == "--regions":
            regions_ = args[i + 1]; i += 2
        elif a == "--maf":
            j = i + 1
            maf = []
            if j < len(args) and not args[j].startswith("--"):
                maf = [args[j]]; j += 1
            i = j
        elif a == "--extract":
            j = i + 1
            while j < len(args) and not args[j].startswith("--"):
                ext.append(args[j]); j += 1
            i = j
        else:
            i += 1
    return bfile, regions_, maf, ext


def outputs(prefix):
    """sha256 of the matrix and of the list of variants, '-' where a file is not there."""
    r = []
    for suf in (MAT, MAT + ".vars"):
        p = prefix + suf
        r.append(sha(p) if os.path.exists(p) else "-")
    return r


def run(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    return p.returncode, p.stderr.decode(errors="replace")

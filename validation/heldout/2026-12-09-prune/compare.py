#!/usr/bin/env python3
"""Compare plink_fast's runs (port_<way>/<id>/) with the original's (expected/<id>/), as the
manifest records it. Every file the original wrote, byte for byte (the log normalised by
normlog.py, on both sides; .nosex is not written by the port, as its documents say), the
set of files, and the exit status. Writes results.tsv and prints the counts.

Kinds: identical; refusal_documented (status 2 with a line starting 'plink_fast:', on a call
marked 'refuse'); refusal_of_ported (the same on a call marked 'ok'); result_where_refusal
(a call marked 'refuse' that the port ran; 'same' or 'differs' from the original);
differs (first difference given).

  python3 compare.py [EXPECTED_DIR]
"""
import hashlib, os, sys
from normlog import normalise_log

ROOT = os.path.dirname(os.path.abspath(__file__))
WAYS = ["default", "plain", "threads1", "threads4"]

def manifest():
    rows = [l.rstrip("\n").split("\t") for l in open(f"{ROOT}/manifest.tsv")]
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:]]

def port_files(d):
    out = {}
    for f in sorted(os.listdir(d)):
        if f in ("stderr.txt", "status.txt") or f.endswith(".nosex"):
            continue
        b = open(f"{d}/{f}", "rb").read()
        if f.endswith(".log"):
            out[f + ".norm"] = normalise_log(b.decode("utf-8", "replace")).encode()
        else:
            out[f] = b
    return out

def first_diff(a, b):
    if b"\0" not in a and b"\0" not in b:
        la, lb = a.split(b"\n"), b.split(b"\n")
        for i in range(max(len(la), len(lb))):
            x = la[i] if i < len(la) else b"<end>"
            y = lb[i] if i < len(lb) else b"<end>"
            if x != y:
                return f"line {i + 1}: original {x[:120]!r} port {y[:120]!r}"
    for i in range(max(len(a), len(b))):
        if i >= len(a) or i >= len(b) or a[i] != b[i]:
            return f"byte {i}: sizes {len(a)} {len(b)}"
    return "?"

def compare(row, way, expdir):
    name = row["id"]
    d = f"{ROOT}/port_{way}/{name}"
    if not os.path.isdir(d):
        return None
    st = open(f"{d}/status.txt").read().strip()
    err = open(f"{d}/stderr.txt", "rb").read().decode("utf-8", "replace")
    got = port_files(d)
    exp = {f: open(f"{expdir}/{name}/{f}", "rb").read() for f in sorted(os.listdir(f"{expdir}/{name}"))}
    # the expected files must be those the manifest holds
    for item in filter(None, row["outputs"].split(",")):
        f, h = item.split("=")
        assert hashlib.sha256(exp[f]).hexdigest() == h, (name, f, "expected output does not match the manifest")
    refused = st == "2" and any(l.startswith("plink_fast:") for l in (err + "\n" + got.get("out.log.norm", b"").decode()).split("\n"))
    diffs = []
    if st != row["status"]:
        diffs.append(f"status: original {row['status']} port {st}")
    for f in sorted(set(exp) | set(got)):
        if f not in got:
            diffs.append(f"{f}: not written by the port")
        elif f not in exp:
            diffs.append(f"{f}: written by the port only")
        elif exp[f] != got[f]:
            diffs.append(f"{f}: {first_diff(exp[f], got[f])}")
    if row["expect"] == "refuse":
        kind = "refusal_documented" if refused else ("result_where_refusal_same" if not diffs else "result_where_refusal_differs")
    elif refused and diffs:
        kind = "refusal_of_ported"
    else:
        kind = "identical" if not diffs else "differs"
    msg = next((l for l in err.split("\n") if l.startswith("plink_fast:")), "") if refused else "; ".join(diffs)
    return kind, msg

if __name__ == "__main__":
    expdir = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/expected"
    counts = {}
    with open(f"{ROOT}/results.tsv", "w") as out:
        out.write("id\tway\texpect\tkind\tdetail\n")
        for row in manifest():
            for way in WAYS:
                r = compare(row, way, expdir)
                if r is None:
                    continue
                kind, msg = r
                counts[(way, kind)] = counts.get((way, kind), 0) + 1
                out.write(f"{row['id']}\t{way}\t{row['expect']}\t{kind}\t{msg}\n")
    for k in sorted(counts):
        print(*k, counts[k], sep="\t")

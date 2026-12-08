#!/usr/bin/env python3
"""Phase 2: compare the tool's outputs (GOTDIR) with expected/, by the rules of compare_rules.txt.

  compare.py GOTDIR [EXPDIR=expected] > report

Prints one line per call: name, kind, verdict, details; then a summary.
Verdicts: identical | differs | exit_differs | refused (tool exit 2 where PLINK ran) |
crash (signal / exit < 0) | timeout | (unported) refused_clearly / not_refused.
"""
import json, os, sys

H = os.path.dirname(os.path.abspath(__file__))
os.chdir(H)
GOT = sys.argv[1]
EXP = sys.argv[2] if len(sys.argv) > 2 else "expected"

EXCLUDE_PREFIXES = ("Hostname:", "Working directory:", "Start time:", "End time:", "Random number seed:")


def log_kept(lines, lenient=False):
    out = []
    for l in lines:
        s = l.rstrip("\n")
        if s.startswith(EXCLUDE_PREFIXES):
            continue
        if s.endswith("MB for main workspace.") and "MB RAM detected" in s:
            continue
        if s.startswith("Using ") and (s.endswith(" thread.") or s.endswith(" threads.") or "threads (no multithreaded" in s):
            continue
        if lenient and not s.strip():
            continue
        out.append(s)
    return out


def first_diff_lines(a, b):
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else "<EOF>"
        y = b[i] if i < len(b) else "<EOF>"
        if x != y:
            return i + 1, x[:200], y[:200]
    return None


def first_diff_bytes(pa, pb):
    a = open(pa, "rb").read()
    b = open(pb, "rb").read()
    if a == b:
        return None
    la = a.decode("latin-1").split("\n")
    lb = b.decode("latin-1").split("\n")
    d = first_diff_lines(la, lb)
    if d is None:
        return ("bytes", "", "")
    return d


def rd(p):
    return open(p).read().strip() if os.path.exists(p) else None


def compare_plain(c, dest_e, dest_g):
    """clump / r calls: returns (verdict, [details], notes)."""
    det, notes = [], []
    ee, ge = rd(f"{dest_e}/exit_status"), rd(f"{dest_g}/exit_status")
    name = c["name"]
    pref = name if "--out" in c["args"] else "plink"
    if ge == "timeout":
        return "timeout", ["timeout"], notes
    if ge is not None and ge.lstrip("-").isdigit() and int(ge) < 0:
        return "crash", [f"signal {ge}"], notes
    if ee != ge:
        det.append(f"exit expected {ee} got {ge}; stderr: {(rd(f'{dest_g}/stderr') or '')[:200]!r}")
    for ext in ("clumped", "ld"):
        pe, pg = f"{dest_e}/{pref}.{ext}", f"{dest_g}/{pref}.{ext}"
        if os.path.exists(pe) and not os.path.exists(pg):
            det.append(f".{ext} missing in got")
        elif os.path.exists(pg) and not os.path.exists(pe):
            det.append(f".{ext} written by tool, not by PLINK")
        elif os.path.exists(pe):
            d = first_diff_bytes(pe, pg)
            if d:
                det.append(f".{ext} line {d[0]}: expected {d[1]!r} got {d[2]!r}")
    pe, pg = f"{dest_e}/{pref}.log", f"{dest_g}/{pref}.log"
    if os.path.exists(pe):
        if not os.path.exists(pg):
            det.append(".log missing in got")
        else:
            A, B = open(pe, encoding="latin-1").readlines(), open(pg, encoding="latin-1").readlines()
            d = first_diff_lines(log_kept(A), log_kept(B))
            if d:
                dl = first_diff_lines(log_kept(A, True), log_kept(B, True))
                det.append(f".log (strict) line {d[0]}: expected {d[1]!r} got {d[2]!r}" + ("; lenient: identical" if dl is None else f"; lenient line {dl[0]}: expected {dl[1]!r} got {dl[2]!r}"))
    elif os.path.exists(pg):
        notes.append("tool wrote a .log where PLINK wrote none")
    if os.path.exists(f"{dest_e}/{pref}.nosex") and not os.path.exists(f"{dest_g}/{pref}.nosex"):
        notes.append("no .nosex (not claimed)")
    if not det:
        return "identical", det, notes
    if ee != ge and ge == "2" and ee == "0":
        return "refused", det, notes
    if ee != ge:
        return "exit_differs", det, notes
    return "differs", det, notes


def compare_batch(c, dest_e, dest_g):
    det, notes = [], []
    name = c["name"]
    ee, ge = rd(f"{dest_e}/exit_status"), rd(f"{dest_g}/exit_status")
    if ge == "timeout":
        return "timeout", ["timeout"], notes
    if ee != ge:
        det.append(f"exit expected {ee} got {ge}; stderr: {(rd(f'{dest_g}/stderr') or '')[:200]!r}")
    # expected per trait
    exp_traits = [l.rstrip("\n").split("\t") for l in open(f"{dest_e}/expected_traits.tsv")][1:]
    exp_rows = {}
    for l in open(f"{dest_e}/expected_rows.tsv"):
        f = l.rstrip("\n").split("\t")
        exp_rows.setdefault(f[0], []).append(f[1:])
    pg = f"{dest_g}/{name}.clumped.tsv"
    got_rows, got_order = {}, []
    if not os.path.exists(pg):
        det.append("clumped.tsv missing")
    else:
        L = open(pg).read().split("\n")
        if L and L[-1] == "":
            L = L[:-1]
        hdr = L[0].split("\t") if L else []
        if hdr != ["id", "CHR", "F", "SNP", "BP", "P", "TOTAL", "NSIG", "S05", "S01", "S001", "S0001", "SP2"]:
            notes.append(f"clumped.tsv header {hdr}")
        for l in L[1:]:
            f = l.split("\t")
            if f[0] not in got_rows:
                got_order.append(f[0])
            got_rows.setdefault(f[0], []).append(f[1:])
    for tid, td, pex, nc in exp_traits:
        e = exp_rows.get(tid, [])
        g = got_rows.get(tid, [])
        if e != g:
            d = first_diff_lines(["\t".join(x) for x in e], ["\t".join(x) for x in g])
            det.append(f"trait {tid}: clumped rows differ at row {d[0]}: expected {d[1][:150]!r} got {d[2][:150]!r}")
    extra = set(got_rows) - {t[0] for t in exp_traits}
    if extra:
        det.append(f"clumped.tsv has rows for unknown ids {sorted(extra)[:5]}")
    exp_order = [t[0] for t in exp_traits if t[0] in got_rows]
    if got_order != exp_order:
        notes.append("trait order in clumped.tsv differs from first appearance")
    pt = f"{dest_g}/{name}.traits.tsv"
    if not os.path.exists(pt):
        det.append("traits.tsv missing")
    else:
        T = [l.rstrip("\n").split("\t") for l in open(pt) if l.strip()]
        h = T[0]
        rows = {r[0]: dict(zip(h, r)) for r in T[1:]}
        for tid, td, pex, nc in exp_traits:
            r = rows.get(tid)
            if r is None:
                det.append(f"traits.tsv: no row for {tid}")
                continue
            if r.get("status") != pex:
                det.append(f"traits.tsv {tid}: status expected {pex} got {r.get('status')}")
            if r.get("clumps") != nc:
                det.append(f"traits.tsv {tid}: clumps expected {nc} got {r.get('clumps')}")
            # warnings / errors of the trait's PLINK log
            lg = f"{dest_e}/{td}/{td}.log"
            want = [l.strip() for l in open(lg) if l.startswith(("Warning", "Error"))] if os.path.exists(lg) else []
            msg = r.get("message", "")
            for w in want:
                if w not in msg:
                    det.append(f"traits.tsv {tid}: message lacks {w[:100]!r} (has {msg[:100]!r})")
                    break
        if len(rows) != len(exp_traits):
            det.append(f"traits.tsv has {len(rows)} traits, expected {len(exp_traits)}")
    if not det:
        return "identical", det, notes
    if ee != ge:
        return "exit_differs", det, notes
    return "differs", det, notes


def compare_unported(c, dest_e, dest_g):
    ge = rd(f"{dest_g}/exit_status")
    err = (rd(f"{dest_g}/stderr") or "").splitlines()
    msg = err[0][:200] if err else ""
    outs = [f for f in os.listdir(dest_g) if f.startswith(c["name"] + ".")]
    if ge == "2" and msg.startswith("plink_fast:"):
        return "refused_clearly", [f"exit 2: {msg}"], [f"files written: {outs}"] if outs else []
    if ge not in ("0",):
        return "stopped_other", [f"exit {ge}: {msg}"], [f"files written: {outs}"] if outs else []
    return "not_refused", [f"exit {ge}: {msg}; files {outs}"], []


def main():
    calls = json.load(open("calls.json"))
    from collections import Counter
    cnt = Counter()
    for c in calls:
        de, dg = f"{EXP}/{c['name']}", f"{GOT}/{c['name']}"
        if not os.path.exists(dg):
            continue
        if c["kind"] == "unported":
            v, det, notes = compare_unported(c, de, dg)
        elif c["kind"] == "batch":
            v, det, notes = compare_batch(c, de, dg)
        else:
            v, det, notes = compare_plain(c, de, dg)
        cnt[(c["kind"], v)] += 1
        print("\t".join([c["name"], c["kind"], v, " || ".join(det), " || ".join(notes)]))
    print("# summary")
    for k, n in sorted(cnt.items()):
        print("#", k[0], k[1], n)


main()

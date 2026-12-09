#!/usr/bin/env python3
"""Compares the runs of plink_fast (runs/port_<mode>/) with the expected output of PLINK
(expected/) and writes results.tsv: one line per call and mode with the verdict and the
first difference. Verdicts:
  same              every file, the exit status and the log as the rule says
  differs           the first difference is given
  refused_doc       status 2 and a line starting with 'plink_fast:', on a call whose
                    option the documents list as not ported (declared in REFUSE_OK)
  refused_ported    the same on a call the documents say is ported (a failure)
  result_not_refused  a result where the documents say the program refuses (a failure)
Undefined in PLINK (declared before the run): see UNDEFINED; their verdicts are reported
apart and not counted.
"""
import os, sys
from common import *

REFUSE_OK = {"r_gz_opts", "r_range", "r_range_border"}
UNDEFINED = {"t_annot_absent": "PLINK reads past the end of an empty annotation (plink_ld.c, the padding loops at lines 13830 and 13914 of v1.90b7.2)"}
# plink_fast clump with --clump-p2 below --clump-p1: PLINK stops on the command line (5) for
# every trait; the documents say both "an error in PLINK and here" and "2 for a bad command
# line". Accepted: exit 2 with no output, or exit 1 with every trait at status 5.
P2_BELOW = {"m_p2_below_p1"}
MODES = ["t4", "t1", "plain"]

def first_diff(a, b):
    if a == b:
        return None
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i in range(max(len(la), len(lb))):
        x = la[i] if i < len(la) else b"<end of file>"
        y = lb[i] if i < len(lb) else b"<end of file>"
        if x != y:
            return f"line {i + 1}: PLINK {x[:150]!r} | port {y[:150]!r}"
    return "differs (no line found)"

def rd(p):
    with open(p, "rb") as f:
        return f.read()

def refused(d):
    st = int(rd(os.path.join(d, "_status")))
    err = rd(os.path.join(d, "_stderr")).decode(errors="replace")
    log = rd(os.path.join(d, "out.log")).decode(errors="replace") if os.path.exists(os.path.join(d, "out.log")) else ""
    return st == 2 and any(l.startswith("plink_fast:") for l in (err + "\n" + log).split("\n"))

def cmp_plink(name, e, d):
    diffs = []
    est, pst = int(rd(os.path.join(e, "status"))), int(rd(os.path.join(d, "_status")))
    if est != pst:
        diffs.append(f"exit status: PLINK {est}, port {pst}")
    ef = sorted(os.listdir(os.path.join(e, "files")))
    pf = sorted(x for x in os.listdir(d) if x.startswith("out.") and x not in ("out.log", "out.nosex"))
    if ef != pf:
        diffs.append(f"files: PLINK {ef}, port {pf}")
    for x in ef:
        if x in pf:
            fd = first_diff(rd(os.path.join(e, "files", x)), rd(os.path.join(d, x)))
            if fd:
                diffs.append(f"{x} {fd}")
    strict = "-"
    el, pl = os.path.join(e, "log.filtered"), os.path.join(d, "out.log")
    if os.path.exists(el) != os.path.exists(pl):
        diffs.append(f"log: PLINK {'wrote' if os.path.exists(el) else 'did not write'} one, port {'did' if os.path.exists(pl) else 'did not'}")
    elif os.path.exists(el):
        praw = rd(pl).decode(errors="surrogateescape")
        fd = first_diff(rd(el), filter_log(praw).encode(errors="surrogateescape"))
        if fd:
            diffs.append(f"log {fd}")
        strict = "strict_same" if rd(el) == praw.encode(errors="surrogateescape") else "strict_differs"
    return diffs, strict

def split_tsv(b):
    return [l.split("\t") for l in b.decode().split("\n") if l != ""]

def cmp_multi(name, e, d):
    diffs = []
    order = rd(os.path.join(e, "order")).decode().split()
    pst = int(rd(os.path.join(d, "_status")))
    st = {t: int(rd(os.path.join(e, "traits", t, "status"))) for t in order}
    if name in P2_BELOW:
        if pst == 2 and not os.path.exists(os.path.join(d, "out.clumped.tsv")):
            return [], "-"
        if pst == 1 and all(v == 5 for v in st.values()):
            pass  # compared below as usual
        else:
            return [f"--clump-p2 below --clump-p1: exit {pst}"], "-"
    want = 1 if any(v != 0 for v in st.values()) else 0
    if pst != want:
        diffs.append(f"exit status: expected {want}, port {pst}")
    pfdir = os.path.join(d, "pf")
    has_pf = os.path.isdir(pfdir) or name not in ("m_p2_nofiles",)
    rows, header = [], None
    for t in order:
        ef = os.path.join(e, "traits", t, "files", t + ".clumped")
        pp = os.path.join(pfdir, t + ".clumped")
        if name != "m_p2_nofiles":
            if os.path.exists(ef) != os.path.exists(pp):
                diffs.append(f"pf/{t}.clumped: PLINK {'wrote' if os.path.exists(ef) else 'did not write'} it, port {'did' if os.path.exists(pp) else 'did not'}")
            elif os.path.exists(ef):
                fd = first_diff(rd(ef), rd(pp))
                if fd:
                    diffs.append(f"pf/{t}.clumped {fd}")
        if os.path.exists(ef):
            lines = [l.split() for l in rd(ef).decode().split("\n") if l.strip()]
            header = lines[0]
            rows += [[t] + l for l in lines[1:]]
    ct = os.path.join(d, "out.clumped.tsv")
    if not os.path.exists(ct):
        diffs.append("out.clumped.tsv not written")
    else:
        got = split_tsv(rd(ct))
        if header is not None and got and got[0][1:] != header:
            diffs.append(f"out.clumped.tsv header {got[0]} vs id + {header}")
        if got[1:] != rows:
            for i in range(max(len(rows), len(got) - 1)):
                a = rows[i] if i < len(rows) else None
                b = got[i + 1] if i + 1 < len(got) else None
                if a != b:
                    diffs.append(f"out.clumped.tsv row {i + 1}: PLINK {a} | port {b}")
                    break
    tt = os.path.join(d, "out.traits.tsv")
    if not os.path.exists(tt):
        diffs.append("out.traits.tsv not written")
    else:
        got = split_tsv(rd(tt))
        h = got[0]
        ids = [r[h.index("id")] for r in got[1:]] if "id" in h else None
        if ids != order:
            diffs.append(f"out.traits.tsv ids {ids} vs {order}")
        else:
            for r in got[1:]:
                t = r[h.index("id")]
                log = rd(os.path.join(e, "traits", t, "log.filtered")).decode()
                if "status" in h and int(r[h.index("status")]) != st[t]:
                    diffs.append(f"out.traits.tsv {t} status {r[h.index('status')]} vs PLINK {st[t]}")
                cc = [c for c in h if "clump" in c]
                n = 0
                for l in log.split("\n"):
                    if l.startswith("--clump: ") and "clump" in l:
                        n = int(l.split()[1])
                if cc and r[h.index(cc[0])] != str(n):
                    diffs.append(f"out.traits.tsv {t} {cc[0]} {r[h.index(cc[0])]} vs PLINK {n}")
                err = [l for l in log.split("\n") if l.startswith("Error:")]
                if err and " ".join(err[0].split()) not in " ".join("\t".join(r).split()):
                    diffs.append(f"out.traits.tsv {t}: PLINK's message '{err[0]}' not in the row {r}")
    return diffs, "-"

def main():
    out = []
    for name, kind, args in read_calls():
        e = os.path.join(HERE, "expected", name)
        verdicts = []
        for mode in MODES:
            d = os.path.join(HERE, "runs", f"port_{mode}", name)
            if not os.path.exists(os.path.join(d, "_status")):
                verdicts.append((mode, "not_run", "", "-")); continue
            if refused(d):
                v = "refused_doc" if name in REFUSE_OK else "refused_ported"
                err = rd(os.path.join(d, "_stderr")).decode(errors="replace").strip().split("\n")[-1]
                verdicts.append((mode, v, err[:200], "-")); continue
            diffs, strict = (cmp_plink if kind == "plink" else cmp_multi)(name, e, d)
            if name in REFUSE_OK:
                verdicts.append((mode, "result_not_refused", "; ".join(diffs)[:400], strict))
            else:
                verdicts.append((mode, "same" if not diffs else "differs", "; ".join(diffs)[:600], strict))
        for mode, v, det, strict in verdicts:
            tag = "undefined:" + v if name in UNDEFINED else v
            out.append((name, mode, tag, strict, det))
    with open(os.path.join(HERE, "results.tsv"), "w") as f:
        f.write("name\tmode\tverdict\tlog_strict\tdetail\n")
        for r in out:
            f.write("\t".join(r) + "\n")
    from collections import Counter
    by = Counter((m, v) for _, m, v, _, _ in out)
    for k in sorted(by):
        print(k, by[k])
    calls = {}
    for n, m, v, _, _ in out:
        calls.setdefault(n, set()).add(v)
    print("calls same in all three modes:", sum(1 for v in calls.values() if v == {"same"}), "of", len(calls))

main()

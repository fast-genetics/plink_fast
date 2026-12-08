#!/usr/bin/env python3
"""The inputs of the answer key (tests/key/inputs), made from the variant names of the
synthetic panel tests/key/panel with a fixed generator. Run from the repository root:
    python3 validation/key/make_inputs.py
Nothing here is random between runs, and nothing is real data."""
import os
out = "tests/key/inputs"; os.makedirs(out, exist_ok=True)
ids = [l.split()[1] for l in open("tests/key/panel/panel.bim")]
state = [0x9E3779B97F4A7C15]
def rnd():
    x = state[0]; x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF; x ^= x >> 7; x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF; state[0] = x; return x
def unif(): return (rnd() >> 11) / 2.0**53
def pval():
    e = int(unif() * 40); return "%.3g" % (max(unif(), 1e-3) * 10.0**(-e))
def write(name, lines): open(os.path.join(out, name), "w").write("".join(l + "\n" for l in lines))
def table(rows, header="SNP P"): return [header] + ["%s %s" % r for r in rows]
allp = [(i, pval()) for i in ids]
write("all.txt", table(allp))
sub = [allp[k] for k in range(0, len(allp), 6)]
write("subset.txt", table(sub))
sh = sub[:]; 
for k in range(len(sh) - 1, 0, -1):
    j = rnd() % (k + 1); sh[k], sh[j] = sh[j], sh[k]
write("shuffled.txt", table(sh))
write("ties.txt", table([(i, "1e-8") for i, _ in sub[:60]] + [(i, "0") for i, _ in sub[60:90]]))
write("duplicates.txt", table(sub[:40] + [(i, pval()) for i, _ in sub[:15]]))
write("not_in_panel.txt", table(sub[:30] + [("absent%d" % k, "1e-9") for k in range(5)]))
write("none_in_panel.txt", table([("absent%d" % k, "1e-9") for k in range(5)]))
write("none_significant.txt", table([(i, "0.5") for i, _ in sub[:30]]))
write("odd_p.txt", table([(sub[0][0], "NA"), (sub[1][0], "nan"), (sub[2][0], "1e-400"), (sub[3][0], "2"), (sub[4][0], "-0.1"), (sub[5][0], "abc"), (sub[6][0], "1E-5"), (sub[7][0], "0.00001"), (sub[8][0], "inf"), (sub[9][0], "1")]))
# p-values stored as 0 and below the smallest double, each variant far from the others and in
# another order than the panel's: PLINK reads 0, 0.0, 1e-400 and 2e-324 as 0 and keeps them
write("zero_p.txt", table([(ids[649], "1e-300"), (ids[249], "1e-320"), (ids[849], "2e-324"), (ids[149], "1e-400"),
                           (ids[749], "1e-5"), (ids[49], "0"), (ids[549], "4.9e-324"), (ids[349], "0.0")]))
write("more_columns.txt", ["CHR SNP BP A1 P OR"] + ["1 %s 100 A %s 1.1" % r for r in sub[:50]])
write("tabs.txt", ["SNP\tP"] + ["%s\t%s" % r for r in sub[:50]])
write("short_line.txt", table(sub[:10]) + [sub[10][0]] + ["%s %s" % r for r in sub[11:20]])
write("blank_lines.txt", ["", "SNP P"] + ["%s %s" % r for r in sub[:10]] + [""] + ["%s %s" % r for r in sub[10:20]])
write("one.txt", table(sub[:1]))
write("two.txt", table(sub[:2]))
write("header_only.txt", ["SNP P"])
open(os.path.join(out, "empty.txt"), "w").close()
write("no_p.txt", ["SNP Q"] + ["%s %s" % r for r in sub[:5]])
write("no_snp.txt", ["ID P"] + ["%s %s" % r for r in sub[:5]])
write("two_p.txt", ["SNP P P"] + ["%s %s 0.1" % r for r in sub[:5]])
# lists for --extract
write("x_block.txt", ids[:40])
write("x_scattered.txt", ids[::37])
write("x_shuffled.txt", [i for i, _ in sh[:30]])
write("x_duplicated.txt", ids[:10] + ids[:4])
write("x_some_absent.txt", ids[:8] + ["absent1", "absent2"])
write("x_none.txt", ["absent1", "absent2"])
write("x_one.txt", ids[:1])
write("x_two.txt", ids[100:102])
open(os.path.join(out, "x_empty.txt"), "w").close()

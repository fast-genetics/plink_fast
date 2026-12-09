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

# ---- cases added after the held-out review of 8 December 2026 (docs/VALIDATION.md) ----
def raw(name, data): open(os.path.join(out, name), "wb").write(data)
# bytes of 0x80 and above in a list for --extract: PLINK ends a name at them
raw("x_bom.txt", b"\xef\xbb\xbf" + "".join(i + "\n" for i in ids[:3]).encode())
raw("x_high_byte.txt", (ids[0] + "é" + ids[1] + "\n" + ids[2][:4] + "é" + ids[2][4:] + "\n" + ids[3] + "\n").encode())
# and in a table for --clump, where PLINK takes them as part of a name
raw("high_byte.txt", ("SNP P\n" + "".join("%s %s\n" % (i[:4] + "é" + i[4:] if k == 2 else i, p) for k, (i, p) in enumerate(sub[:20]))).encode())
raw("bom.txt", b"\xef\xbb\xbf" + "".join(l + "\n" for l in table(sub[:20])).encode())
raw("crlf.txt", "".join(l + "\r\n" for l in table(sub[:50])).encode())
raw("cr_only.txt", "".join(l + "\r" for l in table(sub[:50])).encode())
write("p_junk.txt", table([(sub[0][0], "1e-5x"), (sub[1][0], "1,5e-6"), (sub[2][0], "0x1p-30"), (sub[3][0], "1e-2147483649"),
                           (sub[4][0], "-0"), (sub[5][0], "+1e-7"), (sub[6][0], ".5e-3"), (sub[7][0], "1e-7.5"), (sub[8][0], "3.1e-1006")]))

# other filesets of the same 120 people and 900 variants (tests/key/panel/<name>.*)
import shutil
pan = "tests/key/panel"
bed = open(pan + "/panel.bed", "rb").read()
bim = open(pan + "/panel.bim").read().split("\n")
fam = [l.split() for l in open(pan + "/panel.fam")]
def fileset(name, bed=bed, bim=bim, fam=fam):
    open("%s/%s.bed" % (pan, name), "wb").write(bed)
    open("%s/%s.bim" % (pan, name), "wb").write("\n".join(bim).encode())
    open("%s/%s.fam" % (pan, name), "w").write("".join(" ".join(r) + "\n" for r in fam))
# a .fam file with sexes, a quantitative phenotype, children of two people of the file, and
# people with a parent who is not in it
f = [list(r) for r in fam]
for k, r in enumerate(f):
    r[4] = "12"[k % 2]; r[5] = "-9" if k % 17 == 0 else "%.3f" % (unif() * 10)
for k in range(40, 60): f[k][0] = f[0][0] if k < 50 else f[k][0]; f[k][2], f[k][3] = (f[0][1], f[1][1]) if k < 50 else ("gone1", "gone2")
for k in range(0, 2): f[k][0] = f[0][0]
fileset("pheno", fam=f)
# cases and controls, some missing
g = [list(r) for r in f]
for k, r in enumerate(g): r[5] = "0" if k % 11 == 0 else "-9" if k % 13 == 0 else "12"[k % 3 == 0]
fileset("casecontrol", fam=g)
# a .bed file that does not start with PLINK's bytes
fileset("badmagic", bed=b"\xff\xff\xff" + bed[3:])
# a name with a byte above 0x7f, and names that occur twice
b2 = list(bim); b2[2] = b2[2].replace(ids[2], ids[2][:4] + "é" + ids[2][4:]); fileset("highbyte", bim=b2)
b3 = list(bim); b3[700] = b3[700].replace(ids[700], ids[650]); b3[10] = b3[10].replace(ids[10], "."); b3[11] = b3[11].replace(ids[11], "."); fileset("dupids", bim=b3)

# ---- the LD reports (--r, --r2, --ld): filesets tests/key/panel/ldt_* and lists inputs/ldt_* ----
# Haplotypes that copy the variant before them with some probability, so that there is LD;
# then variants of special kinds. Nothing here is real data.
def ld_fileset(name, n, layout, founders=None, miss=0.02, cm=True, special=True):
    """layout: (chromosome, number of variants, mean spacing in bp) per chromosome."""
    haps = None; rows = []; bimrows = []; k = 0
    for chrom, m, gap in layout:
        pos = 1000; cmv = 0.0
        for j in range(m):
            k += 1
            f = 0.05 + 0.9 * unif()
            if haps is None or j == 0 or unif() < 0.15: haps = [[int(unif() < f) for _ in range(n)] for _ in range(2)]
            else: haps = [[(1 - h if unif() < 0.08 else h) for h in hh] for hh in haps]
            g = [haps[0][s] + haps[1][s] for s in range(n)]            # copies of A2
            g = [(-1 if unif() < miss else x) for x in g]
            kind = k % 23 if special else -1
            if kind == 3: g = [2] * n                                   # one allele only
            elif kind == 5: g = [0] * n
            elif kind == 7: g = [-1] * n                                # no call at all
            elif kind == 9: g = [1] * n                                 # every call heterozygous
            elif kind == 11: g = [(0 if s % 2 else 2) for s in range(n)]  # frequency exactly 0.5
            elif kind == 13: g = [(-1 if s % 5 == 0 else (0 if s % 2 else 2)) for s in range(n)]
            elif kind == 15: g = [(-1 if unif() < 0.4 else x) for x in g]   # many missing calls
            elif kind == 17 and rows: g = list(rows[-1])                # the variant before it
            elif kind == 19 and rows: g = [(-1 if x < 0 else 2 - x) for x in rows[-1]]   # its mirror image
            elif kind == 21: g = [0] * n; g[0] = 1                      # one heterozygous call
            rows.append(g)
            pos += 0 if (k % 29 == 0) else 1 + int(unif() * 2 * gap)    # some variants share a position
            cmv += unif() * gap / 1e5
            a1, a2 = [("A", "G"), ("C", "T"), ("ATT", "A"), ("G", "GCC"), ("T", "C")][k % 5]
            vid = "v%s_%d" % (chrom, j + 1) if k % 31 else "a_rather_long_variant_name_%d" % k
            bimrows.append([str(chrom), vid, ("%.4f" % cmv) if cm else "0", str(pos), a1, a2])
    code = {0: 0, -1: 1, 1: 2, 2: 3}
    data = bytearray(b"\x6c\x1b\x01")
    for g in rows:
        for b in range(0, n, 4):
            byte = 0
            for s in range(b, min(b + 4, n)): byte |= code[g[s]] << (2 * (s - b))
            data.append(byte)
    famrows = []
    for s in range(n):
        famrows.append(["f%d" % (s + 1), "i%d" % (s + 1), "0", "0", "012"[s % 3], "-9"])
    if founders is not None:
        for s in range(founders, n): famrows[s][0] = "f1"; famrows[s][2], famrows[s][3] = "i1", "i2"
        famrows[1][0] = "f1"
    fileset(name, bed=bytes(data), bim=["\t".join(r) for r in bimrows] + [""], fam=famrows)
    return bimrows, famrows, bytes(data)
# 83 people, 77 of them founders; three chromosomes with centimorgans
ba, fa, da = ld_fileset("ldt_a", 83, [(1, 60, 3000), (2, 50, 20000), (5, 40, 400000)], founders=77)
ida = [r[1] for r in ba]
# 200 founders (more than 192), no missing call but for the special variants
bb, fb, db = ld_fileset("ldt_b", 200, [(3, 70, 5000)], miss=0.0)
# 65 people, no missing call at all, chromosome 0 first
bc, fc, dc = ld_fileset("ldt_c", 65, [(0, 12, 5000), (4, 30, 5000)], miss=0.0, special=False)
# 256 people with missing calls, one chromosome, no centimorgans
bd, fd, dd = ld_fileset("ldt_d", 256, [(7, 45, 800)], miss=0.05, cm=False)
def bimlines(rows): return ["\t".join(r) for r in rows] + [""]
# centimorgans that decrease; centimorgans with a "0" after larger ones; positions that decrease
r = [list(x) for x in ba]; r[20][2], r[21][2] = r[21][2], r[20][2]; fileset("ldt_cmuns", bed=da, bim=bimlines(r), fam=fa)
r = [list(x) for x in ba]
for k in (10, 11, 30, 75): r[k][2] = "0"
fileset("ldt_cm0", bed=da, bim=bimlines(r), fam=fa)
r = [list(x) for x in ba]; r[70][2] = "x1"; fileset("ldt_cmbad", bed=da, bim=bimlines(r), fam=fa)
r = [list(x) for x in ba]; r[15][3], r[16][3] = r[16][3], r[15][3]; fileset("ldt_bpuns", bed=da, bim=bimlines(r), fam=fa)
# one founder, and none
f1 = [list(x) for x in fa]
for s in range(2, 83): f1[s][2], f1[s][3] = "i1", "i2"
f1[1][2], f1[1][3] = "i1", "gone"; fileset("ldt_1f", bed=da, bim=bimlines(ba), fam=f1)
f0 = [list(x) for x in f1]; f0[0][2], f0[0][3] = "gone", "gone"; fileset("ldt_0f", bed=da, bim=bimlines(ba), fam=f0)
# a variant with a negative position (PLINK leaves it out), and a name that occurs twice
r = [list(x) for x in ba]; r[4][3] = "-5"; r[40][3] = "-1"; fileset("ldt_neg", bed=da, bim=bimlines(r), fam=fa)
r = [list(x) for x in ba]; r[8][1] = r[2][1]; fileset("ldt_dup", bed=da, bim=bimlines(r), fam=fa)
# lists
write("ldt_x_a.txt", ida[::3])
write("ldt_x_a2.txt", ida[5:60:2] + ida[60:110:7] + ida[110:150:4])
write("ldt_x_few.txt", ida[0:9])
write("ldt_snps.txt", [ida[2], ida[33], ida[61], ida[149]])
write("ldt_snps_some_absent.txt", [ida[2], "absent1", ida[61]])
write("ldt_snps_none.txt", ["absent1", "absent2"])
write("ldt_snps_twice.txt", [ida[2], ida[33], ida[2]])
raw("ldt_snps_oneline.txt", (" ".join([ida[7], ida[8], ida[100]]) + "\t" + ida[120]).encode())
open(os.path.join(out, "ldt_snps_empty.txt"), "w").close()
write("ldt_x_one.txt", [ida[40]])
write("ldt_x_two.txt", [ida[40], ida[41]])
write("ldt_x_odd.txt", [ida[k] for k in (2, 4, 6, 8, 10, 12)])    # the special variants only

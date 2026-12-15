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

after_first = state[0]   # each later section starts from here, so that none depends on another
# ---- the options of --clump (cases co_*): several files, other headers, repeated variants ----
def ptab(n): return [pval() for _ in range(n)]
A = ids[::2]; write("co_a.txt", table(list(zip(A, ptab(len(A))))))
B = ids[::3]; write("co_b.txt", ["CHR SNP BP A1 P OR"] + ["1 %s %d %s %s %.2f" % (i, 100 + k, "ACGT"[k % 4], pval(), 0.5 + unif()) for k, i in enumerate(B)])
C = ids[1::4]; write("co_c.txt", ["MARKER\tPVAL\tINFO"] + ["%s\t%s\tinfo%d" % (i, pval(), k) for k, i in enumerate(C)])
# two candidates for each field, which name different variants and other p-values
F = ids[:120]; write("co_fields.txt", ["ID SNP P PVAL A1"] + ["%s %s %s %s %s" % (F[(k + 7) % 120], i, pval(), pval(), "ACGT"[k % 4]) for k, i in enumerate(F)])
write("co_dup_snp.txt", ["SNP SNP P"] + ["%s %s 1e-5" % (i, i) for i in ids[:5]])
write("co_dup_low.txt", ["SNP ID ID P"] + ["%s %s %s %s" % (i, ids[k + 20], ids[k + 40], pval()) for k, i in enumerate(ids[:20])])
write("co_dup_high.txt", ["ID ID SNP P"] + ["%s %s %s %s" % (i, ids[k + 20], ids[k + 40], pval()) for k, i in enumerate(ids[:20])])
write("co_dup_annot.txt", ["SNP P A1 A1"] + ["%s %s A C" % (i, pval()) for i in ids[:20]])
# a variant on several lines, with p-values on every side of the thresholds
R = ids[300:340]
rep = []
for k, i in enumerate(R):
    rep.append((i, pval()))
    if k % 2 == 0: rep.append((i, ["0.5", "0.04", "0.03", "0.009", "0.0009", "1e-9", "0.06", "1"][(k // 2) % 8]))
    if k % 5 == 0: rep.append((i, ["0.02", "1e-12", "0.2"][(k // 5) % 3]))
write("co_rep.txt", table(rep))
write("co_rep2.txt", table([(i, pval()) for i in R[::3]] + [(i, "0.5") for i in R[1::3]] + [(R[0], "1e-30"), (R[3], "0.03")]))
# p-values at the thresholds of the histogram and of p1 and p2, zeros and ties
T = ids[600:640]
tp = ["0.05", "0.01", "0.001", "0.0001", "0.049999999999999996", "0.050000000000000003", "0.0099999999999999985", "0.010000000000000002",
      "0", "1e-400", "0.0", "1e-8", "1e-8", "1e-8", "1", "0.99", "0.06", "0.02", "0.005", "0.0005"]
write("co_thresh.txt", table([(i, tp[k % len(tp)]) for k, i in enumerate(T)]))
write("co_thresh2.txt", table([(i, tp[(k * 7 + 3) % len(tp)]) for k, i in enumerate(T[::2])]))
# top variants that the panel does not have, in two files
write("co_absent_a.txt", table(list(zip(A[:30], ptab(30))) + [("gone%d" % k, "1e-%d" % (9 - k)) for k in range(6)] + [("gone2", "1e-20"), ("weak1", "0.5")]))
write("co_absent_b.txt", table(list(zip(B[:30], ptab(30))) + [("gone%d" % k, "1e-%d" % (3 + k)) for k in range(4, 9)] + [("other", "0")]))
write("co_short.txt", ["SNP X P"] + ["%s x %s" % (i, pval()) if k % 4 else "%s %s" % (i, pval()) for k, i in enumerate(ids[100:140])])
write("co_neg.txt", table(list(zip(B[:10], ptab(10))) + [(B[10], "-1e-3")] + list(zip(B[11:20], ptab(9)))))
write("co_big_p.txt", table(list(zip(B[:10], ptab(10))) + [(B[10], "1.5")] + list(zip(B[11:20], ptab(9)))))
write("co_one_p.txt", table([(i, "1") for i in ids[:30]]))

# a second synthetic fileset (tests/key/panel/co_mix.*): 123 people of whom 9 are children of
# two others, 360 variants on chromosomes 1, 3 and 5 in blocks of correlated variants, alleles
# of several letters, missing calls, variants with one genotype only and variants without a call
NS, NV = 123, 360
mbim, calls = [], []
names = []
for v in range(NV):
    c = (1, 3, 5)[v // 120]; b = v % 120 // 10
    if v % 10 == 0:
        freq = 0.08 + 0.84 * unif()
        base = [[1 if unif() < freq else 0 for _ in range(NS)] for _ in range(2)]
        bp0 = (v % 120 // 10) * 400000 + int(unif() * 1000) + 1
    flip = 0.02 + 0.3 * unif()
    g = []
    for s in range(NS):
        h = [x ^ (1 if unif() < flip else 0) for x in (base[0][s], base[1][s])]
        g.append(3 if unif() < 0.04 else h[0] + h[1])      # 3: no call
    if v % 47 == 5: g = [0] * NS
    if v % 61 == 7: g = [2] * NS
    if v % 83 == 11: g = [3] * NS
    if v % 97 == 13: g = [3 if s % 3 else g[s] for s in range(NS)]
    a = ("A", "G")
    if v % 9 == 2: a = ("AT", "A")
    if v % 9 == 4: a = ("C", "CAGGT")
    if v % 9 == 6: a = ("GATTACA", "G")
    if v % 31 == 3: a = ("ACGTACGTAC", "ACGTACGTACGT")
    if v % 43 == 9: a = ("0", "T")
    nm = "m%d_%d" % (c, v) if v % 13 else "variant_with_a_long_name_%d" % v
    names.append(nm)
    mbim.append("%d\t%s\t0\t%d\t%s\t%s" % (c, nm, bp0 + (v % 10) * 3000 + int(unif() * 2000), a[0], a[1]))
    calls.append(g)
mbed = bytearray(b"\x6c\x1b\x01")
code = {0: 3, 1: 2, 2: 0, 3: 1}     # copies of the second allele of the .bim line -> the two bits
for g in calls:
    for s in range(0, NS, 4):
        byte = 0
        for k, x in enumerate(g[s:s + 4]): byte |= code[x] << (2 * k)
        mbed.append(byte)
mfam = [["g%d" % (s // 3), "p%d" % s, "0", "0", "12"[s % 2], "-9"] for s in range(NS)]
for s in range(114, NS): mfam[s][0] = "g0"; mfam[s][2], mfam[s][3] = "p1", "p0"
mfam[0][0] = mfam[1][0] = "g0"
open(pan + "/co_mix.bed", "wb").write(bytes(mbed))
open(pan + "/co_mix.bim", "w").write("".join(l + "\n" for l in mbim))
open(pan + "/co_mix.fam", "w").write("".join(" ".join(r) + "\n" for r in mfam))
write("co_m_a.txt", table(list(zip(names, ptab(NV)))))
write("co_m_b.txt", ["SNP P A1 INFO"] + ["%s %s %s %s" % (i, pval(), "ACGT"[k % 4], "x" * (k % 14)) if k % 14 else "%s %s %s" % (i, pval(), "ACGT"[k % 4]) for k, i in enumerate(names[::2])])
# the main panel with nobody a founder, and with two variants out of order
fileset("co_nofounders", fam=[[r[0], r[1], "pa", "ma", r[4], r[5]] for r in fam])
b4 = [l.split("\t") for l in bim]; b4[5][3], b4[6][3] = b4[6][3], b4[5][3]
fileset("co_unsorted", bim=["\t".join(l) for l in b4])
# ---- pruning (--indep-pairwise, --indep-pairphase): filesets of their own, tests/key/prune ----
# Made with a generator of their own, so that nothing above depends on what is added here.
def prune_filesets():
    pr = "tests/key/prune"; os.makedirs(pr, exist_ok=True)
    st = [0x2545F4914F6CDD1D]
    def r64():
        x = st[0]; x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF; x ^= x >> 7; x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF; st[0] = x; return x
    def u(): return (r64() >> 11) / 2.0**53
    def put(name, fam, bim, cols, cut=0):
        # cols: per variant, per sample a genotype 0, 1, 2 (copies of the second allele) or None
        n = len(fam); code = {0: 0, 1: 2, 2: 3, None: 1}
        bed = bytearray(b"\x6c\x1b\x01")
        for col in cols:
            row = bytearray((n + 3) // 4)
            for s, g in enumerate(col): row[s // 4] |= code[g] << (2 * (s % 4))
            bed += row
        open("%s/%s.bed" % (pr, name), "wb").write(bytes(bed[:len(bed) - cut]))
        open("%s/%s.bim" % (pr, name), "w").write("".join("%s\t%s\t0\t%d\t%s\t%s\n" % b for b in bim))
        open("%s/%s.fam" % (pr, name), "w").write("".join(" ".join(f) + "\n" for f in fam))
    def haps(n, m, keep=0.8, miss=0.03):
        # m variants in linkage: a haplotype copies the allele of the variant before it with
        # probability `keep`, else it draws one with the variant's own frequency
        h = [[0] * (2 * n) for _ in range(m)]
        for k in range(m):
            p = 0.05 + 0.9 * u()
            for j in range(2 * n):
                h[k][j] = h[k - 1][j] if k and u() < keep else int(u() < p)
        return [[None if u() < miss else h[k][2 * s] + h[k][2 * s + 1] for s in range(n)] for k in range(m)]
    def people(n, children=(), orphans=()):
        fam = [["f%d" % (s + 1), "i%d" % (s + 1), "0", "0", "0", "-9"] for s in range(n)]
        for s in children: fam[s][0] = "f1"; fam[s][2], fam[s][3] = "i1", "i2"
        for s in (0, 1): fam[s][0] = "f1"
        for s in orphans: fam[s][2], fam[s][3] = "gone1", "gone2"
        return fam
    def names(prefix, chrom, positions): return [(chrom, "%s%d" % (prefix, k + 1), p, "AC"[k % 2], "GT"[k % 2]) for k, p in enumerate(positions)]
    def spaced(m, start, step):
        pos = []; p = start
        for _ in range(m): p += 1 + int(u() * step); pos.append(p)
        return pos

    # a: 131 people, 97 of them founders; chromosomes in the file's order 2, 1, 0, 5, 3, 7
    n = 131
    fam = people(n, children=range(40, 70), orphans=range(100, 104))
    cols = []; bim = []
    c2 = haps(n, 90); bim += names("b", "2", spaced(90, 1000, 9000)); cols += c2
    c1 = haps(n, 70, keep=0.9, miss=0.0)
    # special columns of chromosome 1: copies, a copy with the alleles exchanged, one genotype
    # only, no call at all, heterozygotes only, one genotype and missing calls, many missing
    c1[5] = list(c1[4]); c1[6] = list(c1[4]); c1[9] = [None if g is None else 2 - g for g in c1[8]]
    c1[12] = [0] * n; c1[13] = [None] * n; c1[14] = [1] * n; c1[15] = [None if s % 3 == 0 else 2 for s in range(n)]
    c1[16] = [None if s % 2 == 0 else g for s, g in enumerate(c1[17])]; c1[18] = [None if s % 2 == 1 else g for s, g in enumerate(c1[17])]
    c1[20] = [None if u() < 0.4 else g for g in c1[19]]; c1[21] = [None if u() < 0.4 else g for g in c1[19]]
    c1[0] = [2] * n; c1[69] = [0] * n
    # the same founders' genotypes, other genotypes in the children: only the founders count
    c1[31] = [(g if s not in range(40, 70) else 2) for s, g in enumerate(c1[30])]
    p1 = spaced(70, 5000, 3000); p1[41] = p1[40]; p1[42] = p1[40]; p1[50] = p1[49] + 1000; p1[51] = p1[49] + 1001
    bim += names("a", "1", p1); cols += c1
    c0 = haps(n, 4); bim += names("z", "0", spaced(4, 100, 500)); cols += c0
    c5 = haps(n, 40, keep=0.95, miss=0.1); bim += names("e", "5", spaced(40, 200000, 60000)); cols += c5
    c3 = haps(n, 1); bim += names("c", "3", [777]); cols += c3
    c7 = haps(n, 2, keep=1.0, miss=0.0); bim += names("g", "7", [10, 20]); cols += c7
    put("a", fam, bim, cols)
    ida = [b[1] for b in bim]
    write("../prune/x_mixed.txt", ida[0:20] + ida[90:130] + ida[160:164] + ida[204:207])
    write("../prune/x_two_chr.txt", [ida[3], ida[204]])
    write("../prune/x_zero.txt", ida[160:164] + ida[204:205])
    write("../prune/x_pair.txt", ida[94:96])

    # b: 128 people, all founders, one chromosome; wide: 2000 people, 1930 founders (more
    # than the 1920 PLINK counts in one batch)
    put("b", people(128), names("s", "4", spaced(60, 10, 2000)), haps(128, 60, keep=0.9))
    put("wide", people(2000, children=range(1930, 2000)), names("w", "9", spaced(120, 10, 2000)) + names("v", "10", spaced(30, 10, 2000)),
        haps(2000, 120, keep=0.9, miss=0.01) + haps(2000, 30, keep=0.9, miss=0.0))
    # few people: one founder, two founders, three people
    small = haps(5, 12, keep=0.5, miss=0.1)
    put("founder1", people(5, children=range(2, 5), orphans=[1]), names("q", "1", spaced(12, 10, 100)), small)
    put("founder2", people(5, children=range(2, 5)), names("q", "1", spaced(12, 10, 100)), small)
    put("three", people(3), names("q", "1", spaced(12, 10, 100)), [c[:3] for c in small])
    # few variants: one, two, one beside variants of chromosome 0, none but chromosome 0
    few = haps(20, 6, keep=0.9, miss=0.0)
    put("var1", people(20), names("q", "1", [100]), few[:1])
    put("var2", people(20), names("q", "1", [100, 200]), few[:2])
    put("zero_and_one", people(20), names("z", "0", [100, 200, 300]) + names("q", "6", [100]), few[:4])
    put("zero_only", people(20), names("z", "0", [100, 200, 300]), few[:3])
    # positions that decrease, a chromosome in two pieces, a .bed file cut short
    put("unsorted", people(20), names("q", "1", [100, 300, 200, 400, 500, 600]), few)
    put("split", people(20), names("q", "1", [100, 200]) + names("r", "2", [100, 200]) + names("t", "1", [300, 400]), few)
    put("short", people(20), names("q", "1", [100, 200, 300, 400, 500, 600]), few, cut=3)
    # a variant on the X chromosome: the program refuses the fileset (crates/cli/tests/prune.rs)
    sx = people(20)
    for s, f in enumerate(sx): f[4] = "12"[s % 2]
    put("sexchr", sx, names("q", "1", [100, 200, 300]) + names("x", "23", [100, 200, 300]), few)
    # negative positions (PLINK leaves such a variant out as it loads): one within a chromosome,
    # and the only variant of chromosome 0
    put("negative", people(20), names("z", "0", [-5]) + names("q", "1", [100, -7, 200, 300, 400]), few)
    # big: chromosomes with more variants than 256, 512 and 1024, the window sizes from which
    # --indep-pairphase of PLINK overwrites the genotype totals of the first variants of a
    # window (docs/PLINK_NOTES.md). 84 people, 80 founders; most variants have every call
    # (PLINK then takes cells of the table from the totals), some do not
    def some_missing(cols, every, miss):
        return [[None if k % every == every - 1 and u() < miss else g for g in col] for k, col in enumerate(cols)]
    nb = 84
    cols = some_missing(haps(nb, 640, keep=0.5, miss=0.0), 9, 0.05); bim = names("h", "11", spaced(640, 1000, 2000))
    cols += haps(nb, 300, keep=0.8, miss=0.0); bim += names("k", "12", spaced(300, 1000, 2000))
    cols += some_missing(haps(nb, 1150, keep=0.6, miss=0.0), 5, 0.1); bim += names("n", "13", spaced(1150, 1000, 600))
    put("big", people(nb, children=range(80, 84)), bim, cols)
    idb = [b[1] for b in bim]
    write("../prune/x_big.txt", [i for k, i in enumerate(idb) if k % 7 != 3])
prune_filesets()
# ---- the LD reports (--r, --r2, --ld): filesets tests/key/panel/ldt_* and lists inputs/ldt_* ----
# Haplotypes that copy the variant before them with some probability, so that there is LD;
# then variants of special kinds. Nothing here is real data.
state[0] = after_first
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
# Five columns: no centimorgans. The first variant sets the layout for the whole file.
tiny_fam = [[str(i), "a", "0", "0", "1", "-9"] for i in range(1, 5)]
fileset("ldt_five", bed=bytes.fromhex("6c1b01f80bf0"), fam=tiny_fam,
        bim=["1 s1 100 A C", "1 s2 200 A C", "1 s3 300 A C", ""])
fileset("ldt_five_extra", bed=bytes.fromhex("6c1b01f8000bf0"), fam=tiny_fam,
        bim=["# comment before the first variant line", "", "1 s1 100 A C", "1 skip -1 A C",
             "1 s2 200 A C extra", "1 s3 300 A C extra", ""])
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

# Clumping at an r² boundary, and proxies whose order depends on PLINK's signed
# comparison. Each row lists the number of A/A founders, then the rest are C/C.
def order_panel(n, counts, ps):
    name = "order%d" % n
    people = [[str(i+1), "a", "0", "0", "1", "-9"] for i in range(n)]
    variants = ["1 %s 0 %d A C" % (x, (i+1)*10) for i, x in enumerate("xyz"[:len(counts)])]
    data = bytearray([108, 27, 1])
    for k in counts:
        g = [0]*k + [3]*(n-k) + [0]*3
        data.extend(sum(g[j+m] << (2*m) for m in range(4)) for j in range(0, n, 4))
    fileset(name, bed=data, bim=variants+[""], fam=people)
    write(name+".txt", table(zip("xyz", ps)))

order_panel(6, [4, 3], ["1e-9", "1e-8"])
order_panel(10, [6, 5, 4], ["1e-9", ".001", ".002"])

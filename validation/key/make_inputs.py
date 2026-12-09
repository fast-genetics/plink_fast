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
prune_filesets()

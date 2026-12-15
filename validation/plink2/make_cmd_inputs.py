#!/usr/bin/env python3
"""The filesets and lists of the answer key of the plink2 LD command (tests/key2/panels and
tests/key2/inputs), made with a fixed generator. Run from the repository root:
    python3 validation/plink2/make_cmd_inputs.py
The key itself is then made by make_cmd_key.sh with the pinned plink2
(container/original/plink2_original.def).
Nothing here is random between runs, and nothing is real data."""
import os
root = "tests/key2"
pan = os.path.join(root, "panels"); inp = os.path.join(root, "inputs")
os.makedirs(pan, exist_ok=True); os.makedirs(inp, exist_ok=True)
state = [0x2545F4914F6CDD1D]
def rnd():
    x = state[0]; x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF; x ^= x >> 7; x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF; state[0] = x; return x
def unif(): return (rnd() >> 11) / 2.0**53

def genotypes(n, m, miss, block=8):
    """m variants of n samples, in blocks of correlated variants: the count of the first
    allele (0, 1, 2) or None for a missing call. Some variants are rare, some monomorphic."""
    rows = []; hap = None
    for v in range(m):
        if v % block == 0 or hap is None:
            f = [0.5, 0.3, 0.12, 0.04, 0.008, 0.2][(v // block) % 6]
            hap = [[1 if unif() < f else 0 for _ in range(n)] for _ in range(2)]
        else:   # a copy of the block's haplotypes with some alleles switched
            sw = [0.02, 0.1, 0.3][v % 3]
            hap = [[a ^ 1 if unif() < sw else a for a in h] for h in hap]
        row = [hap[0][s] + hap[1][s] for s in range(n)]
        row = [None if unif() < miss else g for g in row]
        rows.append(row)
    return rows

def bed_bytes(rows, n):
    out = bytearray([0x6c, 0x1b, 0x01])
    code = {2: 0, None: 1, 1: 2, 0: 3}      # hom A1, missing, het, hom A2
    for row in rows:
        b = bytearray((n + 3) // 4)
        for s, g in enumerate(row): b[s // 4] |= code[g] << (2 * (s % 4))
        out += b
    return bytes(out)

def write(path, data):
    with open(path, "wb") as f: f.write(data if isinstance(data, bytes) else data.encode())

def fam_text(n, parents=lambda s: ("0", "0"), sex=lambda s: "2", sep="\t"):
    return "".join(sep.join(["per%d" % s, "per%d" % s, parents(s)[0], parents(s)[1], sex(s), "-9"]) + "\n" for s in range(n))

def bim_text(vars_, sep="\t"):
    return "".join(sep.join([c, i, "0", str(p), a1, a2]) + "\n" for c, i, p, a1, a2 in vars_)

def variants(chroms, m, prefix="v", step=1000):
    """m variants spread over the chromosomes in order, positions ascending, with a few pairs
    at one position."""
    per = m // len(chroms); out = []
    for k, c in enumerate(chroms):
        cnt = per if k < len(chroms) - 1 else m - per * (len(chroms) - 1)
        pos = 10000
        for j in range(cnt):
            pos += 0 if (j % 17 == 5) else 1 + rnd() % step
            a = "ACGT"[rnd() % 4]; b = "ACGT".replace(a, "")[rnd() % 3]
            out.append((c, "%s%s_%d" % (prefix, c, j), pos, a, b))
    return out

def fileset(name, n, vars_, rows, **fam):
    write(os.path.join(pan, name + ".bed"), bed_bytes(rows, n))
    write(os.path.join(pan, name + ".bim"), bim_text(vars_))
    write(os.path.join(pan, name + ".fam"), fam_text(n, **fam))

# ---- a: three chromosomes, 130 samples (2 over a multiple of 64), 2 % missing; variants
#      without a single call, one monomorphic variant, singletons
n = 130; va = variants(["1", "2", "22"], 300); ra = genotypes(n, 300, 0.02)
for v in (7, 120, 121, 250): ra[v] = [None] * n            # no call at all
ra[40] = [2] * n; ra[41] = [0] * n                          # monomorphic
ra[60] = [1] + [0] * (n - 1); ra[61] = [0] * (n - 2) + [1, None]   # singletons
ra[62] = [1, 1] + [0] * (n - 2); ra[63] = [2] + [0] * (n - 1); ra[64] = [1, 1, 1] + [0] * (n - 3)   # maf at and around 0.01
fileset("a", n, va, ra)
# the same panel as one fileset per chromosome
for c in ("1", "2", "22"):
    k = [i for i, v in enumerate(va) if v[0] == c]
    fileset("a_chr" + c, n, [va[i] for i in k], [ra[i] for i in k])
# ---- nf: 67 samples of which a third have parents (plink2 leaves them out of LD)
n = 67; vn = variants(["3"], 60, "n"); rn = genotypes(n, 60, 0.05)
fileset("nf", n, vn, rn, parents=lambda s: ("per1", "per2") if s % 3 == 2 else (("per0", "0") if s == 10 else ("0", "0")))
# ---- s64, s65, s63, s3, s2, s1: sample counts at and around the word sizes
for n in (64, 65, 63, 3, 2, 1):
    fileset("s%d" % n, n, variants(["4"], 40, "s"), genotypes(n, 40, 0.03 if n > 3 else 0.0, block=5))
# ---- big: 1,100 samples, variants with 1,024 and more missing calls (another route of the kernel)
n = 1100; vb = variants(["5", "6"], 48, "b"); rb = genotypes(n, 48, 0.01)
for v, k in ((3, 1024), (4, 1023), (20, 1090), (30, 1099), (31, 1100)): rb[v] = [None] * k + rb[v][k:]
fileset("big", n, vb, rb)
# ---- chrname: chromosomes written as chr1, chr2; x: with sex chromosomes and others;
#      males: male samples on autosomes
n = 50; vc = variants(["chr1", "chr2"], 40, "c"); rc = genotypes(n, 40, 0.02)
rc[5] = [1] + [0] * (n - 1); rc[6] = [1, None] + [0] * (n - 2); rc[7] = [2] + [0] * (n - 1)     # maf exactly 0.01, just above, 0.02
fileset("chrname", n, vc, rc)
vx = variants(["1", "X", "Y", "XY", "MT", "0"], 60, "x"); rx = genotypes(n, 60, 0.02)
fileset("x", n, vx, rx, sex=lambda s: "1" if s % 2 else "2")
vx2 = [(c if c != "X" else "23", i, p, a, b) for c, i, p, a, b in vx if c in ("1", "X")]
fileset("x23", n, vx2, [rx[k] for k, v in enumerate(vx) if v[0] in ("1", "X")], sex=lambda s: "1" if s % 2 else "2")
fileset("males", n, vc[:20], rc[:20], sex=lambda s: ["1", "2", "0"][s % 3])
vctg = [("1", "g1", 100, "A", "C"), ("1", "g2", 200, "A", "C"), ("contig7", "g3", 100, "A", "C"), ("contig7", "g4", 300, "G", "C")]
fileset("contig", n, vctg, rc[:4])
# ---- odd: space-separated files, duplicate names, alleles of several letters and '0'/'.',
#      a variant line with 7 fields is damage (below)
vo = [("7", ["dup", "dup", "rsA", "rsB", "rsC", "rsD", "dup", "rsE", "rsF", "rsG"][k], 500 + 100 * k, ["A", "ACGT", "0", ".", "A", "T", "G", "<DEL>", "A", "C"][k], ["G", "A", "C", "T", "0", ".", "GA", "T", "A", "C"][k]) for k in range(10)]
ro = genotypes(n, 10, 0.02, block=5)
write(os.path.join(pan, "odd.bed"), bed_bytes(ro, n)); write(os.path.join(pan, "odd.bim"), bim_text(vo, " ")); write(os.path.join(pan, "odd.fam"), fam_text(n, sep=" "))
# ---- order: positions not ascending within a chromosome; split: a chromosome in two parts
vu = [("8", "u%d" % k, p, "A", "C") for k, p in enumerate([100, 300, 200, 400, 250, 500, 600, 700])]
fileset("order", n, vu, rc[:8])
vs = [(c, "p%d" % k, 100 * (k + 1), "A", "C") for k, c in enumerate(["8", "8", "9", "9", "8", "8", "10", "10"])]
fileset("split", n, vs, rc[:8])
# order2: one chromosome out of order between two that are in order; chrorder: chromosomes
# not in ascending order; chrnames8: one chromosome under four names; negorder: out of order
# beside a negative coordinate
def named(name, prefix, rows, k=8): fileset(name, n, [(c, "%s%d" % (prefix, i), q, "A", "C") for i, (c, q) in enumerate(rows)], rc[:k])
named("order2", "w", [("8", 100), ("8", 300), ("8", 350), ("9", 200), ("9", 150), ("9", 500), ("10", 600), ("10", 700)])
named("chrorder", "w", [("8", 100), ("8", 300), ("7", 200), ("7", 400), ("3", 250), ("3", 500), ("10", 600), ("10", 700)])
named("chrnames8", "w", [("8", 100), ("8", 300), ("chr8", 350), ("CHR8", 400), ("08", 450), ("8", 500), ("10", 600), ("10", 700)])
named("negorder", "w", [("8", 100), ("8", 300), ("8", -5), ("8", 200), ("8", 450), ("8", 500), ("10", 600), ("10", 700)])
vz = [("9", "z%d" % k, p, "A", "C") for k, p in enumerate([0, 1, 5, 5, 2147483645, 2147483646])]
fileset("pos", n, vz, rc[:6])
vneg = [("9", "q%d" % k, p, "A", "C") for k, p in enumerate([100, -5, 200, -1, 300, 400])]
fileset("negpos", n, vneg, rc[:6])
vcm = [("9", "m%d" % k, 100 * (k + 1), "A", "C") for k in range(6)]
write(os.path.join(pan, "cm.bed"), bed_bytes(rc[:6], n)); write(os.path.join(pan, "cm.fam"), fam_text(n))
write(os.path.join(pan, "cm.bim"), "".join("9\tm%d\t%s\t%d\tA\tC\n" % (k, ["0", "0.5", "1.25e0", "-1", "2", "3"][k], 100 * (k + 1)) for k in range(6)))
# ---- one copy of A1 or A2 among the calls. 625 calls distinguish multiplying by
#      the reciprocal of the allele count from dividing by that count.
rare = [[1] + [g] * (nobs - 1) + [None] * (1000 - nobs) for nobs in (1000, 625) for g in (0, 2)]
rare += [[0, 2, 1, None] * 250, [None] * 1000]
fileset("rare", 1000, [("1", name, 100 * (k + 1), "A", "C") for k, name in
                        enumerate(["a1_1000", "a2_1000", "a1_625", "a2_625", "common", "nocall"])], rare)
# ---- damaged filesets, each a copy of a small good one (s3) with one thing wrong
good = {e: open(os.path.join(pan, "s3." + e), "rb").read() for e in ("bed", "bim", "fam")}
def damaged(name, **repl):
    for e in ("bed", "bim", "fam"):
        d = repl.get(e, good[e])
        if d is not None: write(os.path.join(pan, name + "." + e), d)
bl = good["bim"].split(b"\n")
damaged("bad_bed_short", bed=good["bed"][:-1])
damaged("bad_bed_long", bed=good["bed"] + b"\xff")
damaged("bad_bed_magic", bed=b"\x6c\x1b\x02" + good["bed"][3:])
damaged("bad_bed_sample_major", bed=b"\x6c\x1b\x00" + good["bed"][3:])
damaged("bad_bed_empty", bed=b"")
damaged("bad_bed_header_only", bed=good["bed"][:3])
damaged("bad_bed_absent", bed=None)
damaged("bad_bim_absent", bim=None)
damaged("bad_fam_absent", fam=None)
damaged("bad_bim_5fields", bim=b"\n".join([bl[0], b"\t".join(bl[1].split(b"\t")[:5])] + bl[2:]))
damaged("bad_bim_7fields", bim=b"\n".join([bl[0], bl[1] + b"\textra"] + bl[2:]))
damaged("bad_bim_pos_text", bim=b"\n".join([bl[0], bl[1].replace(bl[1].split(b"\t")[3], b"12a")] + bl[2:]))
damaged("bad_bim_pos_float", bim=b"\n".join([bl[0], bl[1].replace(bl[1].split(b"\t")[3], b"1.5e4")] + bl[2:]))
damaged("bad_bim_empty", bim=b"")
damaged("bad_bim_blank_line", bim=b"\n".join(bl[:5] + [b""] + bl[5:]))
damaged("bad_bim_no_newline", bim=good["bim"][:-1])
damaged("bad_bim_crlf", bim=good["bim"].replace(b"\n", b"\r\n"))
damaged("bad_bim_comment", bim=b"#chrom\tid\tcm\tpos\ta1\ta2\n" + good["bim"])
damaged("bad_fam_empty", fam=b"")
damaged("bad_fam_3fields", fam=b"per0\tper0\t0\n" + good["fam"].split(b"\n", 1)[1])
damaged("bad_fam_5fields", fam=b"".join(b"\t".join(l.split(b"\t")[:5]) + b"\n" for l in good["fam"].split(b"\n") if l))
damaged("bad_fam_extra_sample", fam=good["fam"] + b"per9\tper9\t0\t0\t2\t-9\n")
damaged("bad_fam_no_founder", fam=good["fam"].replace(b"\t0\t0\t", b"\tpa\tma\t"))
damaged("bad_fam_one_founder", fam=good["fam"].replace(b"\t0\t0\t", b"\tpa\tma\t", 2))
damaged("bad_fam_zero_iid", fam=good["fam"].replace(b"per1\tper1", b"per1\t0"))
damaged("bad_fam_dup_id", fam=good["fam"].replace(b"per1\tper1", b"per0\tper0"))
damaged("bad_fam_crlf", fam=good["fam"].replace(b"\n", b"\r\n"))
damaged("bad_fam_no_newline", fam=good["fam"][:-1])
bf = good["bim"].split(b"\n")[0].split(b"\t")
def bim_line1(chr_=None, pos=None, extra=b""): return b"\n".join([b"\t".join([chr_ or bf[0], bf[1], bf[2], pos or bf[3], bf[4], bf[5]]) + extra] + bl[1:])
damaged("bad_bim_cm", bim=bim_line1(chr_=b"3").replace(b"\t0\t", b"\tNA\t", 1))
damaged("bad_bim_alt", bim=good["bim"].replace(b"\tA\tC\n", b"\tA,G\tC\n", 1))
damaged("bad_bim_ref", bim=good["bim"].replace(b"\tA\tC\n", b"\tA\tC,G\n", 1))
damaged("bad_bim_missing_alt", bim=good["bim"].replace(b"\tA\tC\n", b"\tA,.\tC\n", 1))
damaged("bad_bim_header", bim=b"#CHROM\tID\tCM\tPOS\tALT\tREF\n" + good["bim"])
damaged("bad_bim_interior_hash", bim=b"\n".join(bl[:3] + [b"#x"] + bl[3:]))
damaged("bad_bim_first_5fields", bim=b"\n".join([b"\t".join(bf[:2] + bf[3:])] + bl[1:]))
damaged("bad_bim_first_4fields", bim=b"\n".join([b"\t".join(bf[:4])] + bl[1:]))
damaged("bad_bim_first_8fields", bim=bim_line1(extra=b"\tx\ty"))
damaged("bad_bim_trailing_blank", bim=good["bim"] + b"\n\n")
damaged("bad_bim_leading_space", bim=b"  " + good["bim"])
damaged("bad_bim_pos_max", bim=bim_line1(pos=b"2147483647"))
damaged("bad_bim_pos_none", bim=bim_line1(pos=b"abc"))
damaged("bad_bim_pos_plus", bim=bim_line1(pos=b"+00" + bf[3]))
damaged("bad_bim_pos_huge", bim=bim_line1(pos=b"99999999999"))
damaged("bad_bim_pos_minus_text", bim=bim_line1(pos=b"-x"))
damaged("bad_bim_chr30", bim=good["bim"].replace(b"4\t", b"30\t", 1))
damaged("bad_bim_chr27_all", bim=b"".join(l.replace(b"4\t", b"27\t", 1) + b"\n" for l in bl if l))
fl = [l for l in good["fam"].split(b"\n") if l]
damaged("bad_fam_header", fam=b"#FID\tIID\tPAT\tMAT\tSEX\tPHENO\n" + good["fam"])
damaged("bad_fam_comment", fam=b"#comment\n" + good["fam"])
damaged("bad_fam_interior_hash", fam=b"\n".join(fl[:1] + [b"#x"] + fl[1:]) + b"\n")
damaged("bad_fam_blank_line", fam=b"\n".join(fl[:1] + [b""] + fl[1:]) + b"\n")
damaged("bad_fam_trailing_blank", fam=good["fam"] + b"\n\n")
damaged("bad_fam_same_fid", fam=good["fam"].replace(b"per1\tper1", b"per0\tperB"))
damaged("bad_fam_7fields", fam=b"\n".join([fl[0], fl[1] + b"\textra", fl[2]]) + b"\n")
damaged("bad_fam_spaces", fam=b"  " + b"\n".join(fl) + b"  \n")

# ---- lists for --extract and tables of regions
ids = [v[1] for v in va]
def lines(name, ls): write(os.path.join(inp, name), "".join(l + "\n" for l in ls))
lines("x_block.txt", ids[16:48])
lines("x_spread.txt", ids[::7])
lines("x_shuffled.txt", [ids[(k * 37) % 300] for k in range(80)])
lines("x_some_absent.txt", ids[100:130] + ["absent1", "absent2"])
lines("x_none.txt", ["absent1", "absent2"])
lines("x_one.txt", [ids[10]])
# Fixed frames from zstd -q -c on v1_11 to v1_30 and v1_31 to v1_40, one ID
# per line on stdin. The first filename has no extension, so detection needs the magic.
z1 = bytes.fromhex("28b52ffd0458350200440276315f31310a76315f31323334353637383932303132333435363738390a"
                   "76315f33300a11004004dc81c68008b8038d011170173482c58008b8038d011170071a8b50e67723b2f1")
z2 = bytes.fromhex("28b52ffd0458350100c876315f33310a76315f3332333435363738390a76315f34300a07040240c00106041c602973358f4799")
write(os.path.join(inp, "x_zstd"), z1)
write(os.path.join(inp, "x_concat.zst"), z1 + z2)
write(os.path.join(inp, "x_truncated.zst"), z1 + z2[:-2])
write(os.path.join(inp, "x_corrupt.zst"), z1[:-1] + b"\x00")
# gzip -n on v1_11 and v1_12, one per line.
write(os.path.join(inp, "x_gzip.gz"), bytes.fromhex("1f8b08000000000002032b338c3734e42a0392465c0088215c3f0c000000"))
lines("x_nocall.txt", [ids[6], ids[7], ids[8]])
lines("x_twice.txt", ids[10:20] + ids[15:25])
lines("x_same_line.txt", [" ".join(ids[0:5]), "\t".join(ids[5:9]) + "  ", "", ids[9] + "\r"])
write(os.path.join(inp, "x_empty.txt"), "")
write(os.path.join(inp, "x_no_newline.txt"), "\n".join(ids[30:40]))
write(os.path.join(inp, "x_bom.txt"), b"\xef\xbb\xbf" + "".join(i + "\n" for i in ids[30:40]).encode())
lines("x_dup.txt", ["dup", "rsB"])
lines("x_x_chr1.txt", [v[1] for v in vx if v[0] == "1"][2:9])
lines("x_x_mixed.txt", [v[1] for v in vx if v[0] in ("1", "X")][5:15])
lines("x_order_sorted.txt", ["u0", "u1", "u3"])
lines("x_chr2.txt", [i for i in ids if i.startswith("v2_")][10:60])
def pos(k): return va[k][2]
c1 = [k for k, v in enumerate(va) if v[0] == "1"]; c2 = [k for k, v in enumerate(va) if v[0] == "2"]; c22 = [k for k, v in enumerate(va) if v[0] == "22"]
regions = [
    ("r1_all", "1", 1, 10**9), ("r1_first", "1", pos(c1[0]), pos(c1[30])), ("r1_mid", "1", pos(c1[35]) - 1, pos(c1[70]) + 1),
    ("r1_nocall", "1", pos(c1[5]), pos(c1[9])), ("r1_one", "1", pos(c1[12]), pos(c1[12])), ("r1_none", "1", pos(c1[12]) + 1, pos(c1[13]) - 1 if pos(c1[13]) - 1 > pos(c1[12]) else pos(c1[12]) + 1),
    ("r1_before", "1", 1, 5), ("r1_after", "1", 10**8, 2 * 10**8), ("r1_rare", "1", pos(c1[56]), pos(c1[68])),
    ("r2_all", "2", 1, 10**9), ("r2_part", "2", pos(c2[20]), pos(c2[75])), ("r22_all", "22", 0, 2147483647), ("r22_tail", "chr22", pos(c22[60]), pos(c22[99])),
    ("r1_overlap", "chr1", pos(c1[20]), pos(c1[50])),
]
def table(name, rows, header="region_id\tchr\tstart\tend"): write(os.path.join(inp, name), header + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))
table("regions.tsv", regions)
table("regions_shuffled.tsv", regions[::-1] + [("r_unknown", "17", 1, 1000), ("r_x", "X", 1, 1000)])
table("regions_ok.tsv", [r for r in regions if r[0] not in ("r1_none", "r1_before", "r1_after")])
table("regions_extra_cols.tsv", [(r[0], "note", r[2], r[1], r[3]) for r in regions[:4]], "region_id\tnote\tstart\tchr\tend")
table("regions_bad_end.tsv", [("a", "1", 100, 50)])
table("regions_bad_number.tsv", [("a", "1", "x", 50)])
table("regions_dup_id.tsv", [("a", "1", 1, 50), ("a", "1", 1, 60)])
table("regions_bad_id.tsv", [("a/b", "1", 1, 50)])
table("regions_no_col.tsv", [("a", "1", 1)], "region_id\tchr\tstart")
# ---- the regions as single runs of plink2: cases of the key, made here so that the table of
#      regions and the cases cannot drift apart
R = "--r-unphased square bin4 ref-based"
with open(os.path.join(root, "cases_regions.tsv"), "w") as f:
    f.write("name\tport\targs\n")
    for k, (rid, c, a, b) in enumerate(regions + [("r_unknown", "17", 1, 1000), ("r_x", "X", 1, 1000)]):
        port = "refused" if c == "X" else "same"
        w = "--bfile panels/a --chr %s --from-bp %d --to-bp %d" % (c, a, b)
        f.write("reg_%s\t%s\t%s %s\n" % (rid, port, w, R))
        f.write("regmaf_%s\t%s\t%s --maf 0.01 %s\n" % (rid, port, w, R))
        if k < 6: f.write("regx_%s\t%s\t%s --force-intersect --extract inputs/x_spread.txt %s\n" % (rid, port, w, R))
print(len(os.listdir(pan)), "panel files,", len(os.listdir(inp)), "inputs")

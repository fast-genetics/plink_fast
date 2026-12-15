from pathlib import Path as P
import random, shutil, subprocess, os
rng=random.Random(659021)
os.chdir("inputs")
for panel in ('g','hap','rare','l'):
    markers=[r.split()[1] for r in P(panel+'.bim').read_text().splitlines()]
    rng.shuffle(markers)
    for n,ids in [('list',markers[:12]),('sel',markers[8::3]),('part',markers[::2])]:
        P(panel+'.'+n).write_text('\n'.join(ids+ids[:1]+['absent'])+'\n')
    for j in (1,2):
        rng.shuffle(markers)
        pv={x:("%.8g"%10**rng.uniform(-10,0)) for x in markers}
        if panel in ('g','l'):
            for r in P(f'{panel}.trait{j}.sumstats.tsv').read_text().splitlines()[1:]:
                v=r.split()
                pv[v[8]]=v[7]
        for i,p in enumerate(['1e-435','0','0.0001','0.01','1e-50','0.05','1.0','NA']):
            pv[markers[i]]=p
        P(f'{panel}.{j}').write_text('SNP P Z GROUP\n'+''.join(f'{x} {pv[x]} {-3+i*.125:g} G{i%3}\n' for i,x in enumerate(markers))+f'{markers[8]} 1e-6 0 R\n')
def clone(dest,source='g'):
    for ext in ['.bed','.bim','.fam']:
        shutil.copy(source+ext,dest+ext)
for a in ['dup','cut','cm','flip','back','famdup','alone','missfam','badcm','tied','five','indel','nomiss','six','long']:
    clone(a)
def rows(p):
    return [r.split() for r in P(p).read_text().splitlines()]
def wr(p,r):
    P(p).write_text(''.join('\t'.join(v)+'\n' for v in r))
P('cut.bed').write_bytes(P('g.bed').read_bytes()[:-3])
for a in ['dup','cm','flip','back','badcm','tied','five','indel','long']:
    r=rows(a+'.bim')
    if a=='dup':r[6][1]=r[2][1]
    if a=='badcm':r[5][2]='uh'
    if a=='back':r[4][3]='5'
    if a=='indel':r[2][4]='ACG';r[9][5]='CA'
    if a=='long':r[2][4]='ACG'*18
    if a=='tied':r[3][3]=r[2][3]
    if a=='five':r=[v[:2]+v[3:] for v in r]
    if a=='cm':
        for i,v in enumerate(r):v[2]=f'{(i//2)*.013:.5f}'
    if a=='flip':
        b=bytearray(P('g.bed').read_bytes())
        for i,v in enumerate(r):
            if i%3==0:
                v[4:]=v[4:][::-1]
                for j in range(257):
                    off=3+65*i+j//4
                    shift=2*(j%4)
                    if (b[off]>>shift)&3 in (0,3):b[off]^=3<<shift
        P('flip.bed').write_bytes(b)
    wr(a+'.bim',r)
for a in ['famdup','alone','missfam','nomiss','six']:
    r=rows(a+'.fam')
    if a=='famdup':r[-1]=r[0]
    if a=='alone':
        for v in r[1:]:v[2]='id1'
    if a=='missfam':
        for v in r:v[2]='dad'
    if a=='nomiss':
        for i,v in enumerate(r):v[4]=str(1+i%2);v[5]='1'
    if a=='six':
        for v in r[6:]:v[2]='id3'
    wr(a+'.fam',r)
P('none').write_text('absent\n')
P('other').write_text('s2\ns5\ns16\ns21\ns8\n')
P('single').write_text('s1\n')
P('alt').write_text('SNP P MARKER PV Z GROUP\ns1 .5 s2 1e-10 2 ZZ\ns2 0 s5 1 3 QQ\ns10 .08 s11 .001 3 WW\n')
for file,contents in [('bad','s1 -0.1\ns2 1e-8'),('dupcol','P\ns1 1e-8 .01'),('empty','s3 0.8\ns4 0.9'),('one','s1 1e-500'),('odd','NA 1e-10\ns2 1e-3\ns8 .03\ns7 0\ns4 2e-400\ns4 1e-200\ns6 NA\nunknown 0\ns1 1e-5'),('weird','s1 1e-6\ns2 .\ns3 nan\ns4 inf\ns5 1e-6\ns6 2\ns7 5e-324\ns8 .2e-310')]:
    P(file).write_text(('SNP P ' if file=='dupcol' else 'SNP P\n')+contents+'\n')
P('mis').write_text('ABC SNP IDX\n2 s1 3\n')
P('regions').write_text('region_id\tchr\tstart\tend\nA\t9\t30004366\t30150000\nB\t14\t30000000\t30300000\nC\t9\t2\t1000\nD\t18\t1\t40000\nE\t9\t30004366\t30004366\n')
P('traits').write_text('id\trsid\tpval\n'+''.join(f'{tr}\t{v[0]}\t{v[1]}\n' for tr in ('odd','one','bad','empty','g.1','g.2') for v in rows(tr)[1:]))
for n in (9,49,50,64,129):
    a='edge'+str(n)
    r=[[str(i+1),'i','0','0',str(1+i%2),'-9'] for i in range(n)]
    wr(a+'.fam',r)
    b=bytearray([108,27,1])
    seqs=['0022222233','3322222200','2222222222','0033222222','2233002222','1111111111','0000000000','3333333333','0102030103','3132303130','0003332202','2222330003','0231','1313','0101','3210','1111001233']
    wr(a+'.bim',[['3',f'u{i+1}',str(i/10),str(500*i+5),'A','C'] for i in range(len(seqs))])
    for seq in seqs:
        gen=[int(seq[j%len(seq)]) for j in range(n)]+[0]*3
        b.extend(sum(gen[j+k]<<(2*k) for k in range(4)) for j in range(0,n,4))
    P(a+'.bed').write_bytes(b)


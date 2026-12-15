from pathlib import Path as P
import json,random,shutil,numpy as np
rng=random.Random(659023)
calls=json.loads(P('calls.json').read_text())[:4096]
def add(a,opts):
    cmd=['--bfile','../inputs/'+a,*opts.split(),'--out','z']
    assert not any(z==cmd for _,_,z in calls)
    calls.append(['x%03d'%(len(calls)+1-4096),2 if '--r-unphased' in cmd else 1,cmd])
def triplet(name,fam,bim,code):
    P(f'inputs/{name}.fam').write_text('\n'.join(fam)+'\n')
    P(f'inputs/{name}.bim').write_text('\n'.join('\t'.join(row) for row in bim)+'\n')
    b=np.pad(code,((0,0),(0,(-len(fam))%4)))
    P(f'inputs/{name}.bed').write_bytes(bytes([108,27,1])+(b[:,::4]+4*b[:,1::4]+16*b[:,2::4]+64*b[:,3::4]).astype('uint8').tobytes())
bim=[x.split() for x in P('inputs/g.bim').read_text().splitlines()]
fam=P('inputs/g.fam').read_text().splitlines()
code=np.fromfile('inputs/g.bed',dtype=np.uint8,offset=3).reshape(137,65)
code=np.column_stack([code[:,i//4]>>(2*(i%4))&3 for i in range(257)])
order=rng.sample(range(257),257)
triplet('shuffle',[fam[i] for i in order],bim,code[:,order])
for label in ['chrs','uns','idlen','revid','map']:
    b=[x.copy() for x in bim]
    for i,x in enumerate(b):
        if label=='chrs':x[0]=['3','9','1','7'][i//40]
        if label=='uns':x[0]=['3','9','1','3'][i//40]
        if label=='idlen' and i==37:x[1]='chr1:28348:A:C'+'z'*48
        if label=='revid':x[1]='s'+str(137-i)
        if label=='map':x[2]=str(round((i%25)*.01,2))
    triplet(label,fam,b,code)
r=np.random.default_rng(659024)
for n in [1025,65537]:
    b=[x.copy() for x in bim]
    code=r.choice([0,2,3],size=(137,n),p=[.25,.50,.25]).astype('uint8')
    code[1]=code[0].copy()
    code[2]=np.where(code[0]==2,2,3-code[0])
    code[5,0:20]=1
    code[6,0:20]=0
    code[7,0:20]=3
    code[8]=3
    code[8,0]=2
    code[9]=3
    code[9,0]=0
    code[10]=1
    code[10,1:6]=[2,0,3,2,2]
    code[12:]=np.where(r.random((125,n))<.001,1,code[12:])
    triplet('big'+str(n),[f'f{i} i{i} 0 0 2 -9' for i in range(n)],b,code)
for a in ('shuffle','chrs','uns','idlen','revid','map','big1025','big65537'):
    for opt in ('--r square bin --keep-allele-order','--r2 triangle bin4','--r2 with-freqs --ld-window-r2 0 --ld-window 20','--r in-phase dprime-signed --ld-window-r2 0 --ld-window-cm .02','--ld s1 s3','--ld s2 s11 hwe-midp','--indep-pairwise 22 3 .23','--indep-pairphase 20kb 1 .15','--clump ../inputs/g.1','--clump ../inputs/g.1,../inputs/g.2 --clump-p1 .1 --clump-p2 .2 --clump-verbose --clump-best --clump-annotate Z,GROUP','--r-unphased bin ref-based','--r-unphased triangle bin4 ref-based --maf 0.0001','--r-unphased square0 bin ref-based --extract ../inputs/g.sel','--r-unphased bin4 ref-based --chr 1 --from-bp 1 --to-bp 61000 --maf .3','--r2 inter-chr with-freqs --ld-snp s1','--r2 --ld-snps s1-s4,s12-s14 --ld-window-r2 0'):
        add(a,opt)
assert len(calls)==4224
P('calls.json').write_text(json.dumps(calls,indent=1)+'\n')


from pathlib import Path as P
import random,json
rng=random.Random(659022)
ch=rng.choice
def ids(a):
    return [r.split()[1] for r in P('inputs/'+a+'.bim').read_text().splitlines()]
cases=[]
seen=set()
def add(a,args,name=None):
    v=2 if '--r-unphased' in args else 1
    cmd=('--bfile ../inputs/'+a+' '+args+' --out z').replace('@','../inputs/').split()
    if tuple(cmd) in seen:return
    seen.add(tuple(cmd))
    cases.append([name or 't%04d'%(len(cases)+1),v,cmd])
def two(s='',opts='square bin4'):
    return f'--r-unphased {opts} ref-based '+s
add('g','--indep-pairwise 22 3 .23','chain')
for a in ['g','hap','rare','l']:
    for j in (1,2):
        add(a,'--clump @'+a+'.'+str(j))
    for m in ['--indep-pairwise','--indep-pairphase']:
        for w in ('31','29kb','27 kb'):add(a,f'{m} {w} 3 .32')
    for m in ('--r','--r2'):
        for opt in ['','with-freqs','in-phase','d','dprime','dprime-signed','yes-really','--ld-window 5','--ld-window-kb 3','--ld-window-r2 0','--ld-window-cm .02','--ld-snp '+ids(a)[0],'--ld-snps '+ids(a)[4]+'-'+ids(a)[10],'--ld-snp-list @'+a+'.list']:
            add(a,m+' '+opt)
        if a!='l':
            for opt in ('inter-chr','triangle','square','square0','bin','bin4','square spaces','triangle bin','square0 bin4','square --keep-allele-order','triangle --extract @'+a+'.sel'):
                add(a,m+' '+opt)
    if a!='l':
        for shape in ('','square','square0','triangle'):
            for enc in ('bin','bin4'):
                add(a,two('',shape+' '+enc))
        for flt in ['--maf','--maf 0','--maf .01','--maf .5','--chr 1','--chr 9,14','--chr 3-14','--chr 1 --from-bp 1','--chr 1 --to-bp 8000','--extract @'+a+'.sel','--extract @'+a+'.list @'+a+'.part','--chr 1 --from-bp 1 --to-bp 6000 --extract @'+a+'.part --force-intersect']:
            add(a,two(flt))
for a in ['odd','one','bad','empty','g.1','g.2']:
    add('g','--clump @'+a+' --clump-p1 .1 --clump-r2 .4 --clump-p2 .2 --clump-kb 13','trait_'+a)
for r in P('inputs/regions').read_text().splitlines()[1:]:
    n,c,b,e=r.split()
    add('hap',two(f'--chr {c} --from-bp {b} --to-bp {e} --maf .025'),'reg_'+n)
for f in ['odd','one','bad','empty','dupcol','weird','mis','none','absent','alt']:
    add('g','--clump @'+f)
for opt in ['--clump-p1 1','--clump-p2 .001','--clump-kb 0','--clump-r2 0','--clump-verbose','--clump-best','--clump-allow-overlap','--clump-index-first','--clump-replicate','--clump-best --clump-annotate GROUP,Z','--clump-verbose --clump-annotate Z GROUP']:
    add('g','--clump @g.1,@g.2 '+opt)
for opt in ['--clump-snp-field MARKER SNP','--clump-field PV P','--clump-field PV P --clump-snp-field MARKER SNP --clump-verbose']:
    add('g','--clump @alt '+opt)
for a in ['cut','dup','back','famdup','alone','missfam','badcm','tied','indel','nomiss','six','flip','absent']:
    for opt in ['--r2 dprime in-phase --ld-window-r2 0','--r square bin','--r --ld-window-cm .04','--ld s3 s10 hwe-midp','--indep-pairwise 6 2 0.1','--clump @g.1',two(),two('--extract @other --maf .1')]:
        add(a,opt)
for opt in ['--r square','--ld s3 s10','--clump @g.1','--indep-pairwise 20 2 .3']:
    add('five',opt)
for opt in ['--ld s1 x','--ld s2 s2','--ld s1 s3 --r2','--ld s3 s8 --r square bin4','--r2 --extract @none','--r --r','--clump @odd --clump-p1 2','--indep-pairphase 2 1 .6 --extract @single','--ld s1 s2 --extract @single','--r --ld-snps s1,s3-s5,s9','--r2 --ld-snp nope','--r --ld-snp-list @none','--r --extract @absent','--r --ld-window 1','--r square --ld-window 2','--r2 inter-chr --ld-window-r2 .1','--r --ld-window 4 --ld-window-cm 2 --ld-window-kb 1','--indep-pairwise 3 1 0','--indep-pairwise 0 2 .5','--indep-pairphase 5 1 1','--clump @odd --clump-best --clump-verbose','--clump @g.1 @g.2 --clump-annotate Z','--clump @g.1 --clump-field P PVAL --clump-snp-field SNP rsid','--clump @g.trait1.sumstats.tsv --clump-field p_value --clump-snp-field rsid','--r --extract @single','--r triangle --extract @single','--ld s3 s4 hwe-midp','--ld s3 s4','']:
    add('g',opt)
for opt in ['--maf 0.51','--maf -1','--extract @none','--extract @absent','--chr 1 --from-bp 4 --to-bp 7','--chr 1 --from-bp 1 --extract @other','--chr 1 --to-bp 1 --extract @single --force-intersect','--chr 1 --from-bp 0','--chr 1 --from-bp 2 --to-bp 1','--chr 1-22 --from-bp 1','--chr 1 --from-bp 1.5','--chr 1 --chr 1','--maf .01 --maf .05']:
    add('g',two(opt))
for n in [9,49,50,64,129]:
    a='edge'+str(n)
    for opt in ['--r square','--r2 triangle bin','--r square0 bin4 --keep-allele-order','--r2 dprime-signed with-freqs in-phase --ld-window-r2 0','--r2 --ld-window-r2 0','--indep-pairwise 5 1 .4','--indep-pairphase 11 3 .35',two(),two('--maf .5','triangle bin')]:
        add(a,opt)
    for i,j in [(1,2),(4,5),(3,4),(6,4),(8,7),(14,15),(10,9),(12,17)]:
        for opt in ('','hwe-midp'):add(a,f'--ld u{i} u{j} '+opt)
for s in ('--r2 triangle --extract @chain.in','--clump @g.1 --extract @chain.in',two('--extract @chain.in')):
    add('g',s)
ps=['g','rare','hap','flip','indel','cm','tied','edge9','edge64','edge129','six']
names={a:ids(a) for a in ps+['l']}
while len(cases)<4096:
    t=ch(['table','table','clump','clump','prune','prune','ld','ld','matrix','two','two'])
    a=ch(ps)
    if t=='clump':a=ch(['hap','g','rare','flip','cm','l'])
    if t=='prune' and rng.random()<.18:a='l'
    if t=='two' and rng.random()<.06:a='l'
    tag=a if a in ('hap','rare','l') else 'g'
    ext='' if a.startswith('edge') or rng.random()<.55 else f' --extract @{tag}.'+ch(['list','sel','part'])
    keep=ch(['',' --keep-allele-order'])
    m=ch(['--r','--r2'])
    i,j=rng.sample(names[a],2)
    if t=='clump':
        files=ch(['1','2','1,@'+tag+'.2','2 @'+tag+'.1'])
        opt=f'--clump @{tag}.'+files
        for flag,vals in [('p1',['.05','.5','1','1e-8','.001']),('p2',['.002','1','.02','.2']),('kb',['0','2','10','100.5','999']),('r2',['.001','.2','.85','1'])]:
            if rng.random()<.67:opt+=' --clump-'+flag+' '+ch(vals)
        for key in ['allow-overlap','index-first','replicate','verbose','best']:
            if rng.random()<.36 and (key not in ['index-first','replicate'] or len(files)>1):opt+=' --clump-'+key
        if ('-best' in opt or '-verbose' in opt) and rng.random()<.6:opt+=' --clump-annotate '+ch(['Z','GROUP','GROUP,Z','Z GROUP'])
        opt+=ext+keep
    elif t=='prune':
        w=ch([3,5,8,10,20,50,128,201])
        unit=ch(['','kb',' kb'])
        opt=ch(['--indep-pairphase','--indep-pairwise'])+f' {w}{unit} {rng.randint(1,min(5,w))} '+ch(['0','.01','.2','.5','.99','1'])+ext+keep
    elif t=='two':
        c=ch(['9','14']) if a=='hap' else '3' if a.startswith('edge') else '1'
        b=30000000 if a=='hap' else 1
        filt=ch(['',' --chr '+c,' --chr 1-14',' --chr 1,3,9,14'])
        if rng.random()<.5 or a=='l':
            lo=b+ch([0,500,1000,1050,2000])
            hi=lo+ch([2000,7004,9000,31111,48000])
            filt=f' --chr {c} --from-bp {lo} --to-bp {hi}'+(' --force-intersect' if ext else '')
        if ext and rng.random()<.25:ext+=' @'+tag+'.part'
        opt=two(filt+ext+ch(['',' --maf',' --maf 0',' --maf .001',' --maf .025',' --maf .25',' --maf .5']),ch(['','triangle ','square ','square0 '])+ch(['bin','bin4']))
    elif t=='matrix':
        opt=m+' '+ch(['triangle','square','square0'])+ch(['',' spaces',' bin',' bin4'])+keep+ext
    elif t=='ld':
        opt='--ld '+i+' '+j+ch(['',' hwe-midp'])+keep+ch(['','', ' '+m,' '+m+' dprime'])
    else:
        opt=m+ch(['',' d',' dprime',' dprime-signed'])+ch(['',' in-phase'])+ch(['',' with-freqs'])+ch(['',' yes-really'])
        if rng.random()<.12:opt+=' inter-chr'
        else:
            if rng.random()<.55:opt+=' --ld-window '+ch(['2','7','14','500'])
            if rng.random()<.55:opt+=ch([' --ld-window-kb .7',' --ld-window-kb 5',' --ld-window-cm .04',' --ld-window-kb 50'])
        if rng.random()<.75:opt+=' --ld-window-r2 '+ch(['0','.001','.05','.3','1'])
        opt+=ch(['','',' --ld-snp '+i,' --ld-snps '+i+','+j]+([' --ld-snp-list @'+tag+'.list'] if not a.startswith('edge') else []))+ext+keep
    add(a,opt)
P('calls.json').write_text(json.dumps(cases,indent=1)+'\n')


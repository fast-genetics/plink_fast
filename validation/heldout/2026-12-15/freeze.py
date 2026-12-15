from pathlib import Path as P
import hashlib,re,sys,json,shlex,collections
sha=lambda b:hashlib.sha256(b).hexdigest()
calls=json.loads(P('calls.json').read_bytes())
wrappers=[['traits',0,'clump --in ../inputs/traits --bfile ../inputs/g --clump-p1 .1 --clump-r2 .4 --clump-p2 .2 --clump-kb 13 --plink-files by --out z'.split()],['regions',0,'ld --bfile ../inputs/hap --regions ../inputs/regions --maf .025 --out z'.split()]]
def stable(b):
    return b''.join(l for l in b.splitlines(keepends=True) if not re.match(rb'^(?:Hostname:|Working directory:|Start time:|End time:|Random number seed:|[0-9]+ Mi?B RAM detected|Using (?:up to )?\d+ (?:compute )?thread)',l))
def norm(b):
    body=stable(b).split(b'\n\n',1)[1]
    return b''.join(l for l in body.splitlines(keepends=True) if l.strip() and not re.match(rb'^(?:Ambiguous sex IDs written to |Calculating allele frequencies|Total genotyping rate is |Note: No phenotypes present\.|[0-9]+ phenotype values? loaded from|Among remaining phenotypes,|are missing\.\))',l))
def files(d):
    return {p.name:p.read_bytes() for p in d.iterdir() if p.is_file()}
def expected(n,v,folder='oracle'):
    r=files(P(folder)/n)
    assert 0<=int(r['status'])<125,n
    r.pop('z.nosex',None)
    if v==1:
        if 'z.log' in r:r['err']=r['z.log']=norm(r['z.log'])
    else:
        r.pop('err')
        r.pop('z.log',None)
    return r
def create():
    manifest=['version\t1\tseed 659022 + 659023','rules\tPLINK1 status + exact files, norm(log) == log == stderr, else original stderr; no .nosex. PLINK2 status + data bytes, log + stderr for non-CLI runs, Error on failure, own words. See freeze.py and check.py.','modes\tdefault (exact), --plain (exact)']
    for s in ['opt/plink/plink','opt/plink2/bin/plink2','opt/plink2/lib/libquadmath.so.0','plink_fast','simulate.py','gen.sh','retrieve.py','prep.py','cases.py','extras.py','calls.json','freeze.py','ref','batch.py','originals.py','check.py']:
        manifest.append('sha256\t'+s+'\t'+sha(P(s).read_bytes()))
    for p in sorted(P('inputs').iterdir()):
        if p.is_file():manifest.append('input\t'+p.name+'\t'+sha(p.read_bytes()))
    for n,v,cmd in calls:
        r=expected(n,v)
        manifest.append('\t'.join(['run',n,'plink'+str(v),shlex.join(cmd),'exit='+r['status'].decode()]))
        for f,b in sorted(files(P('oracle',n)).items()):
            if f=='z.log':b=stable(b)
            manifest.append('\t'.join(['upstream',n,f,sha(b)]))
        for f,b in sorted(r.items()):
            manifest.append('\t'.join(['expected',n,f,sha(b)]))
        if P('repeat',n).exists():
            assert r==expected(n,v,'repeat'),n
            assert stable(P('oracle',n,'z.log').read_bytes())==stable(P('repeat',n,'z.log').read_bytes())
    for n,v,cmd in wrappers:
        members=[a for a,_,_ in calls if a.startswith('trait_' if n=='traits' else 'reg_')]
        manifest.append('\t'.join(['batch',n,shlex.join(cmd),'exit=1',','.join(members)]))
    return ('\n'.join(manifest)+'\n').encode()
if __name__=='__main__':
    m=create()
    if P('manifest.tsv').exists():assert P('manifest.tsv').read_bytes()==m
    else:P('manifest.tsv').write_bytes(m)
    print(len(m),sha(m))
    print(collections.Counter((v,int(P('oracle',n,'status').read_text())) for n,v,_ in calls))


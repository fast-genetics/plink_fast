from freeze import *
import subprocess as sp,csv,os,concurrent.futures as cf
exe=P('plink_fast').resolve()
def compare(want,got):
    dif=[]
    for f in sorted(set(want)|set(got),key=lambda s:(0 if s=='status' else 2 if s=='z.log' else 3 if s=='err' else 1,s)):
        if f not in want:dif.append(f+' unexpected');continue
        if f not in got:dif.append(f+' missing');continue
        a,b=want[f],got[f]
        if a!=b:
            i=next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y),min(len(a),len(b)))
            if '.bin' in f and not f.endswith('.vars'):
                val=lambda x:x[i:i+8].hex()
            else:
                val=lambda x:repr(x[i:i+55])
            dif.append('%s byte %d expected %s got %s'%(f,i+1,val(a),val(b)))
    return dif
def launch(c,mode):
    n,v,cmd=c
    d=P(mode,n)
    d.mkdir()
    r=sp.run([str(exe),*cmd,*(['--plain'] if mode=='plain' else [])],cwd=d,capture_output=True,timeout=180)
    (d/'status').write_text(str(r.returncode))
    (d/'err').write_bytes(r.stderr)
    if r.stdout:(d/'stdout').write_bytes(r.stdout)
def check_case(c,mode):
    n,v,cmd=c
    want=expected(n,v)
    got=files(P(mode,n))
    extra=[]
    if v==2:
        s=want['status']
        log=got.pop('z.log',None)
        err=got.pop('err',b'')
        if s==b'8':
            if log is not None:extra.append('z.log unexpected on CLI error')
            if not err:extra.append('no diagnostic')
        else:
            if not log:extra.append('z.log missing or empty')
            if log!=err:extra.extend(compare({'err':log or b''},{'err':err}))
            if s!=b'0' and b'Error:' not in (log or b''):extra.append('no Error: in log')
    return compare(want,got)+extra
def check_batch(c,mode):
    n,_,cmd=c
    d=P(mode,n)
    dif=compare({'status':b'1'},{'status':(d/'status').read_bytes()})
    if n=='regions':
        file=d/'z.regions.tsv'
        if not file.is_file():return dif+['missing regions table']
        with file.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
        if [r.get('region_id') for r in rows]!=list('ABCDE'):dif.append('region order/IDs')
        source=list(csv.DictReader(open('inputs/regions'),delimiter='\t'))
        for r,s in zip(rows,source):
            k=s['region_id']
            expected_dir=P('oracle/reg_'+k)
            status=(expected_dir/'status').read_text()
            if r.get('status')!=status:dif.append(k+' status expected '+status+' got '+repr(r.get('status')))
            win=sum(1 for v in P('inputs/hap.bim').read_text().splitlines() if v.split()[0]==s['chr'] and int(s['start'])<=int(v.split()[3])<=int(s['end']))
            ver=expected_dir/'z.unphased.vcor1.bin.vars'
            ok=len(ver.read_bytes().splitlines()) if ver.exists() else 0
            for col,val in dict(**s,n_window=str(win),n_variants=str(ok)).items():
                if r.get(col)!=val:dif.append(f'{k} {col} expected {val} got '+repr(r.get(col)))
            if status!='0' and not r.get('message'):dif.append(k+' missing error message')
            want={k+p.name[1:]:p.read_bytes() for p in expected_dir.glob('z.unphased*')}
            got={p.name:p.read_bytes() for p in (d/'z.ld').glob(k+'.*')}
            dif+=compare(want,got)
    else:
        keys=['odd','one','bad','empty','g.1','g.2']
        file=d/'z.traits.tsv'
        if not file.is_file():return dif+['missing traits table']
        with file.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
        if [r.get('id') for r in rows]!=keys:dif.append('trait order/IDs')
        combined=[]
        for k,r in zip(keys,rows):
            dr=P('oracle/trait_'+k)
            status=(dr/'status').read_text()
            if r.get('status')!=status:dif.append(k+' status expected '+status+' got '+repr(r.get('status')))
            if status!='0':
                msg=(dr/'err').read_text().strip().replace('../inputs/'+k,k+'.txt')
                if msg!=r.get('message'):dif.append(k+' expected '+msg+' got '+repr(r.get('message')))
            cl=dr/'z.clumped'
            expected_rows=[x.split() for x in cl.read_text().splitlines()[1:] if x.strip()] if cl.is_file() else []
            combined.extend([[k,*x] for x in expected_rows])
            if r.get('clumps')!=str(len(expected_rows)):dif.append(k+' clump count')
            if r.get('rows')!=str(len(P('inputs',k).read_text().splitlines())-1):dif.append(k+' input count')
            sub=d/'by'/(k+'.clumped')
            if cl.is_file():
                dif+=compare({sub.name:cl.read_bytes()},{sub.name:sub.read_bytes()} if sub.exists() else {})
        comb=d/'z.clumped.tsv'
        if not comb.is_file():dif.append('missing clumps')
        else:
            actual=[x.split('\t') for x in comb.read_text().splitlines()[1:] if x.strip()]
            dif+=compare({'z.clumped.tsv':str(combined).encode()},{'z.clumped.tsv':str(actual).encode()})
    return dif
def review(c):
    n,v,cmd=c
    result=[n,v,shlex.join(cmd)]
    for mode in ('default','plain'):
        result.append((check_case if v else check_batch)(c,mode))
    if v:
        result.append(compare(files(P('default',n)),files(P('plain',n))))
    return result
def run():
    assert sha(exe.read_bytes())=='314d3ec6c84e7ad56331629933891d26b88ef8fa724e0505256555c43a49a639'
    assert create()==P('manifest.tsv').read_bytes()
    b=bytearray(expected('chain',1)['z.prune.in'])
    obs=bytes(b)
    b[3]^=1
    d=compare({'z.prune.in':bytes(b)},{'z.prune.in':obs})
    print('negative control:',d,flush=True)
    assert len(d)==1 and 'byte 4 ' in d[0]
    for mode in ('default','plain'):
        P(mode).mkdir()
        (P(mode)/'inputs').symlink_to(P('inputs').resolve(),target_is_directory=True)
        with cf.ThreadPoolExecutor(2) as pool:
            list(pool.map(lambda c:launch(c,mode),calls+wrappers))
        print(mode,'complete',flush=True)
    assert sha(exe.read_bytes())=='314d3ec6c84e7ad56331629933891d26b88ef8fa724e0505256555c43a49a639'
    rows=[review(c) for c in calls+wrappers]
    P('first.json').write_text(json.dumps(rows,indent=1)+'\n')
    for col in (3,4,5):
        diff=[r for r in rows if r[1] and r[col]]
        print(col,len(diff),collections.Counter(r[col][0].split()[0] for r in diff))
    print(rows[-2:])
    with open('first-differences.tsv','w') as out:
        print('case','reference','arguments','default vs reference','plain vs reference','plain vs default',sep='\t',file=out)
        for r in rows:
            if any(r[3:]):print(*r[:3],*(x[0] if x else '=' for x in r[3:]),sep='\t',file=out)
if __name__=='__main__':run()


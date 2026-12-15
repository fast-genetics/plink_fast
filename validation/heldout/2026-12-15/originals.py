from pathlib import Path as P
import subprocess as sp, json, sys, os, time, shutil, concurrent.futures as cf
root=P.cwd()
calls=json.loads(P('calls.json').read_text())
def run(c,sub='oracle'):
    name,v,cmd=c
    d=root/sub/name
    if (d/'status').exists():return
    d.mkdir(parents=True,exist_ok=True)
    r=sp.run([str(root/'ref'),str(v),*cmd],cwd=d,stdout=sp.DEVNULL,stderr=sp.PIPE)
    if r.returncode>=125 or r.returncode<0:
        print('Invalid execution',name,r.returncode,r.stderr[:300],flush=True)
        return
    (d/'err').write_bytes(r.stderr)
    (d/'status').write_text(str(r.returncode))
    if name=='chain' and sub=='oracle':
        shutil.copy(d/'z.prune.in','inputs/chain.in')
def rep(c):
    run(c,'repeat')
    run(c)
    name=c[0]
    for f in (root/'oracle'/name).iterdir():
        if f.name!='z.log':assert (root/'repeat'/name/f.name).read_bytes()==f.read_bytes(),f
    print(name,'repeat ok',flush=True)
if __name__=='__main__':
    if sys.argv[1]=='repeat':
        with cf.ThreadPoolExecutor(4) as pool:
            list(pool.map(rep,[calls[0],calls[1],next(c for c in calls if c[1]==2),next(c for c in calls if c[0]=='trait_odd'),next(c for c in calls if c[2][2:4]==['--ld','s3'])]))
    else:
        assert P('inputs/chain.in').exists()
        t=time.monotonic()
        with cf.ThreadPoolExecutor(int(sys.argv[1])) as pool:
            for i,_ in enumerate(pool.map(run,calls),1):
                if i%100==0:print(i,'originals',round(time.monotonic()-t,1),flush=True)


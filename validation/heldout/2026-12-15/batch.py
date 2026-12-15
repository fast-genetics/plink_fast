import shlex,json,subprocess,os
from pathlib import Path as P
from originals import calls,root
batch=P('oracle')
(batch/'inputs').mkdir(exist_ok=True)
s=['#!/bin/sh','set -eu','export OPENBLAS_NUM_THREADS=1','cd /work']
for n,v,cmd in calls:
    b='/opt/plink/plink' if v==1 else 'LD_LIBRARY_PATH=/opt/plink2/lib /opt/plink2/bin/plink2'
    d=batch/n
    if (d/'status').exists():continue
    d.mkdir(exist_ok=True)
    s.extend(['cd /work/'+n,'status=0',b+' '+shlex.join(cmd)+' > /dev/null 2>err || status=$?', 'echo -n "$status" >status','if [ "$status" -ge 125 ]; then echo "Abnormal termination '+n+' $status"; fi'])
(batch/'go.sh').write_text('\n'.join(s)+'\n')
cmd=P('ref').read_text().split('exec ')[-1].split(' run ')[0].split()
subprocess.run([*cmd,'run','--rm','--network','none','-v',str(root/'opt')+':/opt:ro','-v',str(root/'inputs')+':/work/inputs:ro','-v',str(root/'oracle')+':/work','-w','/work','debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e','sh','go.sh'],check=True)


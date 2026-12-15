"""Extract two HapMap 3 r3 windows from the public Marees et al. GWA tutorial.
Source: https://github.com/MareesAT/GWA_tutorial/blob/4481d05936b5acc074c0856fe85ac058e91c9bfa/1_QC_GWAS.zip
Run with Python 3 and git. Outputs are written to the current directory.
"""
from pathlib import Path
from hashlib import sha256
import subprocess, io, zipfile, tempfile

repo = 'https://github.com/MareesAT/GWA_tutorial.git'
rev = '4481d05936b5acc074c0856fe85ac058e91c9bfa'
archive = '1_QC_GWAS.zip'
base = '1_QC_GWAS/HapMap_3_r3_1.'
with tempfile.TemporaryDirectory() as git:
    subprocess.run(['git','init','--bare','-q',git], check=True)
    subprocess.run(['git','-C',git,'fetch','-q','--depth=1',repo,rev], check=True)
    data = subprocess.check_output(['git','-C',git,'show',rev+':'+archive])
if sha256(data).hexdigest() != 'cc7cbeb9bd085c8e48c038a4d802e9671daf6badf063ed7971cf230e11123cdd':
    raise ValueError('Tutorial archive checksum mismatch')
with zipfile.ZipFile(io.BytesIO(data)) as z:
    bed, bim, fam = (z.read(base+ext) for ext in ('bed','bim','fam'))
width = (len(fam.splitlines())+3)//4
assert bed[:3] == b'\x6c\x1b\x01' and len(bed)==3+width*len(bim.splitlines())
markers = bytearray()
geno = bytearray(bed[:3])
for i,row in enumerate(bim.splitlines(keepends=True)):
    fields = row.split()
    if fields[0] in (b'9',b'14') and 30_000_000 < int(fields[3]) < 30_300_000:
        markers.extend(row)
        geno.extend(bed[3+i*width:3+(i+1)*width])
for suffix,content in [('bed',geno),('bim',markers),('fam',fam)]:
    p = Path('hap.'+suffix)
    p.write_bytes(content)
    print(sha256(content).hexdigest(),p,sep='  ')

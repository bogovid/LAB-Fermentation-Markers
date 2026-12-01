import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import time

here=Path(__file__).resolve().parents[1]
base=here.parent/'LAB_FM_PIPELINE_v001'
raw=json.loads((base/'MARKER_CONFIG.json').read_text())
cohort=(base/raw['cohort']).resolve()
src=Path(raw['prokka_root'])
prefix=here/'cache/prokka'
with cohort.open() as f:
    ids=[r['Genome_ID'] for r in csv.DictReader(f,delimiter='\t')]
assert len(ids)==507
start=time.monotonic()

def copy_group(gid):
    d=prefix/gid
    d.mkdir(parents=True,exist_ok=True)
    rows=[]
    for ext in ('tsv','faa','ffn'):
        original=src/gid/f'{gid}.{ext}'
        target=d/original.name
        temp=target.with_suffix('.'+ext+'.partial')
        before=original.stat()
        h=hashlib.sha256()
        with original.open('rb') as i,temp.open('wb') as o:
            while block:=i.read(1024*1024):
                h.update(block)
                o.write(block)
        after=original.stat()
        with temp.open('rb') as f:
            local=hashlib.file_digest(f,'sha256').hexdigest()
        assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
        assert local==h.hexdigest() and temp.stat().st_size==before.st_size
        if target.exists():
            with target.open('rb') as f: existing=hashlib.file_digest(f,'sha256').hexdigest()
            assert existing==local
            temp.unlink()
        else: temp.rename(target)
        rows.append((gid,ext,before.st_size,before.st_mtime_ns,local,str(original),str(target)))
    return rows

with ThreadPoolExecutor(max_workers=4) as pool:
    with (here/'config/prokka_cache_manifest.tsv.tmp').open('w') as f:
        out=csv.writer(f,delimiter='\t',lineterminator='\n')
        out.writerow('Genome_ID format bytes source_mtime_ns sha256 source cache'.split())
        for i,rows in enumerate(pool.map(copy_group,ids),1):
            out.writerows(rows)
            if i%50==0: print(i,'copied and verified',flush=True)
(here/'config/prokka_cache_manifest.tsv.tmp').rename(here/'config/prokka_cache_manifest.tsv')
raw['cohort']=str(cohort)
raw['prokka_root']=str(prefix)
# Validate immutable pressed Pfam indices for each fresh module as well as the model file.
snapshot=base/'logs/pfam_snapshot_identity.txt'
raw['pfam']['index_sha256']={}
for line in snapshot.read_text().splitlines():
    t=line.split()
    if len(t)==2 and len(t[0])==64 and '.h3' in t[1]:
        raw['pfam']['index_sha256'][Path(t[1]).suffix]=t[0]
assert set(raw['pfam']['index_sha256'])=={'.h3f','.h3i','.h3m','.h3p'}
(here/'config/production.json').write_text(json.dumps(raw,indent=2,ensure_ascii=False)+'\n')
print(f'507 assemblies, 1521 files. Elapsed {time.monotonic()-start:.1f} s.',flush=True)

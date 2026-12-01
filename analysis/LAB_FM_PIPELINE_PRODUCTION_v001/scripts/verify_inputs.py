import json
from common import ROOT,BASE,CONFIG,check,sha,tsv

cfg=json.loads((ROOT/'config/production.json').read_text())
for key in CONFIG:
    if key not in ('cohort','prokka_root','pfam'):
        check(CONFIG[key]==cfg[key],f'Scientific configuration mismatch {key}')
for key in CONFIG['pfam']:
    check(CONFIG['pfam'][key]==cfg['pfam'][key],f'Pfam configuration mismatch {key}')
rows=list(tsv(ROOT/'config/prokka_cache_manifest.tsv'))
check(len(rows)==1521,'Unexpected mirror count')
for row in rows:
    check(sha(row['cache'])==row['sha256'],f'Local mirror integrity failure {row["cache"]}')
print('507 Prokka sets, 1521 binary copies verified again. Scientific marker definitions and parameters unchanged.')

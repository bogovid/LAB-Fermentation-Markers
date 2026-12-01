import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
HOME=ROOT.parent
PROD=HOME/'LAB_FM_PIPELINE_PRODUCTION_v001'
CAL=HOME/'LAB_FM_PIPELINE_P05_CALIBRATION_v001'
BASE=HOME/'LAB_FM_PIPELINE_v001'
PFAM=HOME/'LAB_Genome_Platform/databases/pfam/Pfam-A.hmm'

def rows(path):
    with path.open(newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')

def tsv(path, fields, data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()

def fasta(p):
    with p.open() as f:
        h=''
        seq=[]
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                if h:
                    yield h,''.join(seq)
                h=line[1:]
                seq=[]
            elif line:
                assert h, p
                seq.append(line)
        if h:
            yield h,''.join(seq)

def write_fasta(p, data):
    with p.open('w') as f:
        for h,s in data:
            f.write(f'>{h}\n{s}\n')

def logcmd(command, output, logfile):
    import shlex
    with (ROOT/'logs/commands.log').open('a') as f:
        print(shlex.join(map(str,command)),file=f)
    with logfile.open('w') as logs:
        if output:
            with output.open('w') as out:
                subprocess.run(command,stdout=out,stderr=logs,check=True)
        else:
            subprocess.run(command,stdout=logs,stderr=logs,check=True)

def checkpoint(path, artifacts):
    content={str(p.relative_to(ROOT)):sha(p) for p in artifacts}
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(content,sort_keys=True,indent=2)+'\n')
    tmp.replace(path)

def complete(path):
    if not path.is_file():
        return False
    for p,h in json.loads(path.read_text()).items():
        assert sha(ROOT/p)==h, f'Checkpoint digest mismatch {p}'
    return True

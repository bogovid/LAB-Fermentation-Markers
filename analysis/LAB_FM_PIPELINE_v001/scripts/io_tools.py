import csv
import hashlib
from pathlib import Path

def tsv(path, sep='\t'):
    with open(path, encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter=sep)

def write(path, rows, fields):
    with open(path,'w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def digest(seq):
    return hashlib.sha256(seq.encode('ascii')).hexdigest()

def fasta(path, wanted=None):
    """Read complete records; omitted records are never concatenated."""
    header=None
    parts=[]
    take=False
    with open(path,'rb') as f:
        for raw in f:
            if raw.startswith(b'>'):
                if take: yield header,b''.join(parts).decode('ascii')
                header=raw[1:].strip().decode()
                if not header: raise ValueError(f'Empty FASTA identifier in {path}')
                take=wanted is None or header.split()[0] in wanted
                parts=[]
            elif raw.strip():
                if header is None: raise ValueError(f'Missing FASTA header in {path}')
                if take: parts.append(raw.strip())
    if take: yield header,b''.join(parts).decode('ascii')

def fasta_index(path):
    out={}
    for title,seq in fasta(path):
        key=title.split()[0]
        if key in out or not seq: raise ValueError(f'Duplicate or empty FASTA record: {key}')
        out[key]=seq
    return out

def save_fasta(path, records):
    with open(path,'w',encoding='ascii') as f:
        for key,seq in records:
            f.write('>'+key+'\n')
            for i in range(0,len(seq),70): f.write(seq[i:i+70]+'\n')

def fail_if(condition,message):
    if condition: raise ValueError(message)

def verify_package(package):
    p=Path(package)
    count=0
    seen=set()
    for line in (p/'SHA256SUMS.txt').read_text().splitlines():
        expected,name=line.split('  ',1)
        file=(p/name).resolve()
        fail_if(not file.is_relative_to(p.resolve()) or file in seen or sha(file)!=expected,f'Checksum failure: {file}')
        seen.add(file)
        count+=1
    fail_if(not count,f'Empty manifest: {p}')
    return count

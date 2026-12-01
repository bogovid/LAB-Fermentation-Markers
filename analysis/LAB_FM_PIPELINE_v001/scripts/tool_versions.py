import platform
import re
import subprocess
from pathlib import Path
from io_tools import write
base=Path(__file__).resolve().parents[1]
rows=[dict(tool='Python',version=platform.python_version(),purpose='pipeline'),dict(tool='Linux',version=platform.release(),purpose='WSL host')]
for tool,args,purpose,pattern in [
    ('blastp',['-version'],'P02','blastp: (.+)'),
    ('makeblastdb',['-version'],'P02','makeblastdb: (.+)'),
    ('hmmscan',['-h'],'P02',r'HMMER ([^;]+)'),
    ('hmmpress',['-h'],'test fixture',r'HMMER ([^;]+)'),
    ('mafft',['--version'],'future interface',r'(v[^\n]+)')]:
    try:
        p=subprocess.run([tool,*args],capture_output=True,text=True,check=True)
        match=re.search(pattern,p.stdout+p.stderr)
        version=match[1] if match else 'unparsed'
    except (OSError,subprocess.CalledProcessError): version='unavailable'
    rows.append(dict(tool=tool,version=version,purpose=purpose))
rows.append(dict(tool='Pfam-A',version='38.2 (30,134 profiles)',purpose='P02 database'))
write(base/'TOOL_VERSIONS.tsv',rows,list(rows[0]))

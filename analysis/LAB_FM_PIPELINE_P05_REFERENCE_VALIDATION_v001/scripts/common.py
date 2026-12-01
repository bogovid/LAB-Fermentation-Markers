import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent/'LAB_FM_PIPELINE_v001'
PROD=ROOT.parent/'LAB_FM_PIPELINE_PRODUCTION_v001'
P05=ROOT.parent/'LAB_FM_PIPELINE_P05_v001'
M013=ROOT.parent/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'
sys.path.insert(0,str(BASE/'scripts'))
from io_tools import tsv,write,sha,digest,fasta,fasta_index,save_fasta,verify_package
from pipeline import state
def require(x,msg):
    if not x: raise ValueError(msg)
def dump(path,rows,fields=None):
    rows=list(rows)
    write(ROOT/path,rows,fields or list(rows[0]))

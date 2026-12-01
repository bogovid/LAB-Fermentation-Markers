import sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent/'LAB_FM_PIPELINE_v001'
PROD=ROOT.parent/'LAB_FM_PIPELINE_PRODUCTION_v001'
ADHE=ROOT.parent/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'
sys.path.insert(0,str(BASE/'scripts'))
from io_tools import tsv,write,sha,digest,fasta_index,save_fasta,verify_package
from pipeline import state
CONFIG=json.loads((BASE/'MARKER_CONFIG.json').read_text())['markers']
def dump(name,rows,fields=None):
    rows=list(rows)
    write(ROOT/name,rows,fields or list(rows[0]))
def require(test,reason):
    if not test: raise ValueError(reason)

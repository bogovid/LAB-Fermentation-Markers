import re,shutil
from common import *
from diversity import raw_fasta

def executable():
    for e in (os.environ.get('IQTREE_BIN'),shutil.which('iqtree3'),shutil.which('iqtree2'),shutil.which('iqtree'),
              str(HOME/'miniforge3/envs/btsp-iqtree/bin/iqtree3')):
        if e and os.access(e,os.X_OK):
            return e
    raise RuntimeError('IQ-TREE missing; set IQTREE_BIN to the local executable')

def main():
    exe=executable()
    helptext=subprocess.check_output([exe,'-h'],text=True)
    for option in ('--prefix','--alrt','--seed'):
        assert option in helptext,option
    for d in sorted((ROOT/'results/families').iterdir()):
        if not d.is_dir(): continue
        assert complete(d/'_ALIGNMENT.json'),d
        fa=d/'tree_input.faa'
        if not fa.exists() or next(rows(d/'manifest.tsv'))['state']!='prepared_for_alignment':
            print(d.name,'HOLD no eligible tree input',flush=True)
            continue
        cp=d/'_TREE.json'
        if complete(cp): continue
        prefix=d/'p06_ml'
        logcmd([exe,'-s',str(fa),'--seqtype','AA','-m','MFP','-B','1000','--alrt','1000','--bnni',
                '-T','4','--seed','60028','--prefix',str(prefix)],d/'iqtree.stdout',d/'iqtree.stderr')
        tree=d/'p06_ml.treefile'
        leaves=set(re.findall(r'S[0-9a-f]{64}',tree.read_text()))
        assert leaves==set(raw_fasta(fa)) and tree.read_text().strip().endswith(';')
        checkpoint(cp,[fa,tree,d/'p06_ml.iqtree',d/'p06_ml.log'])
        print(d.name,'PASS ML output and tip mapping',flush=True)

if __name__=='__main__': main()

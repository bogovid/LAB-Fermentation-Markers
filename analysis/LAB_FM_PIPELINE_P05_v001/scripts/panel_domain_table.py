import sys
from collections import defaultdict
from common import *
from screen import read_dom

registry=[x for x in tsv(ROOT/'REFERENCE_EVIDENCE_REGISTER.tsv') if x['panel_state']=='sequence_verified']
unique={}
for r in registry:
    seq=fasta_index(ROOT/'panels'/f"{r['marker_id']}.faa")[r['reference_id']]
    h=r['sha256']
    require(digest(seq)==h,'Reference changed before Pfam')
    unique[h]=seq
if sys.argv[1]=='prepare':
    save_fasta(ROOT/'config/unique_panel_sequences.faa',sorted(unique.items()))
else:
    log=(ROOT/'logs/reference_only.hmmscan.log').read_text()
    queried={x.split()[1] for x in log.splitlines() if x.startswith('Query:')}
    require(queried==set(unique) and log.rstrip().endswith('[ok]'),'Incomplete reference-only Pfam run')
    domain=defaultdict(list)
    for r in read_dom(ROOT/'logs/reference_only.domtbl'):
        h=r['protein']
        require(int(r['protein_length'])==len(unique[h]) and 1<=int(r['ali_start'])<=int(r['ali_end'])<=len(unique[h]),'Bad domain coordinates')
        domain[h].append(r)
    def arch(h):
        return ';'.join(f"{x['accession']}:{x['ali_start']}-{x['ali_end']}" for x in sorted(domain[h],key=lambda x:int(x['ali_start']))) or 'NO_GA_HIT'
    dump('config/reference_pfam_architectures.tsv',[dict(marker_id=r['marker_id'],reference_id=r['reference_id'],sha256=r['sha256'],ordered_domains=arch(r['sha256']))
         for r in registry])
    print('Reference Pfam verified',len(unique),'unique sequences and',len(registry),'panel memberships')

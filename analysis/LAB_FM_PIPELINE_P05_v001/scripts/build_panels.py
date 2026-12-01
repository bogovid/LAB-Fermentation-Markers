from collections import Counter
from common import *
import re

public=fasta_index(ROOT/'config/public_reference_sequences.faa')
expanded=fasta_index(ADHE/'ADHE_EXPANDED_REFERENCE_PANEL.faa')
expanded_meta=list(tsv(ADHE/'ADHE_EXPANDED_REFERENCE_METADATA.tsv'))
priorities='UM021 UM026 UM027 UM028 UM008 UM022 UM020 UM025 UM005'.split()
registry=[]
seq_by_marker={m:{} for m in priorities}
fields='marker_id reference_id accession organism role evidence sequence_source literature DOI checked_date length_aa sha256 panel_state exact_cohort_AA qualification_note'.split()
cohort_hash={m:{digest(s) for s in fasta_index(PROD/'results'/m/'P01/unique_proteins.faa').values()} for m in priorities}

def add(row,seq=None):
    m,k=row['marker_id'],row['reference_id']
    require(m in priorities and not any(x['marker_id']==m and x['reference_id']==k for x in registry),f'duplicate reference {m}/{k}')
    if seq is not None:
        require(re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]+',seq) and len(seq)==int(row['expected_aa']),f'invalid reference {m}/{k}')
        value=digest(seq)
        expected=row.get('source_sha256')
        require(not expected or value==expected,f'source hash mismatch {m}/{k}')
        seq_by_marker[m][k]=seq
        row.update(length_aa=len(seq),sha256=value,panel_state='sequence_verified',
                   exact_cohort_AA=int(value in cohort_hash[m]))
    else: row.update(panel_state='literature_lead',length_aa='',sha256='',exact_cohort_AA='')
    registry.append({k:row.get(k,'') for k in fields})

for r in tsv(ROOT/'config/reference_seeds.tsv'): add(r,public[r['sequence_key']])
for r in tsv(ROOT/'config/reference_leads.tsv'): add(r|dict(checked_date='2026-11-28'))
for x in expanded_meta:
    ref=x['Reference_ID']
    for m in ['UM021']+(['UM022'] if x['panel_role'] in ('AdhE','ADH_zinc','ADH_Fe','other_SDR') else []):
        role=x['panel_role']
        if m=='UM022': role={'AdhE':'fusion_differential','ADH_zinc':'zinc_MDR_comparator','ADH_Fe':'Fe_ADH_differential','other_SDR':'SDR_differential'}[role]
        add(dict(marker_id=m,reference_id=ref,accession=x['Accession'],organism=x['Organism'],role=role,
             evidence='experimental_inherited' if x['evidence_level']=='experimental' else 'computational',
             expected_aa=x['expected_aa'],sequence_source=x['sequence_source'],literature=x['literature_source'],
             DOI=x['DOI'],checked_date=x['retrieved_date'],qualification_note=x['evidence_summary'],
             source_sha256=x['sequence_SHA256']),expanded[ref])
audit=ROOT.parent/'LAB_FERMENTATION_MARKERS_AUDIT_v001'
historical_index={Path(x['WSL_path_or_archive_member']).name:x for x in tsv(audit/'EXISTING_RESULTS_INVENTORY.tsv') if x['Evidence_ID']=='R12'}
for m,filename in [('UM026','GC027_pox.faa'),('UM025','GC025_alsD.faa')]:
    old=historical_index[filename]
    path=Path(old['WSL_path_or_archive_member'])
    require(sha(path)==old['SHA256'],'Historical query changed')
    (ref,seq),=fasta_index(path).items()
    add(dict(marker_id=m,reference_id=ref,accession='local:'+ref,organism='Exact assembly resolved via original locus',
       expected_aa=len(seq),role='historical_query',evidence='historical_local',sequence_source=str(path),checked_date='2026-11-28',
       qualification_note='Archived cohort-derived query. No independent protein-specific assay.'),seq)
for m,records in seq_by_marker.items():
    save_fasta(ROOT/'panels'/f'{m}.faa',records.items())
    require(fasta_index(ROOT/'panels'/f'{m}.faa')==records,f'Round-trip {m}')
status=[]
for m,v in CONFIG.items():
    chosen=[r for r in registry if r['marker_id']==m]
    has=[r for r in chosen if r['panel_state']=='sequence_verified']
    c=Counter(r['evidence'] for r in has)
    status.append(dict(marker_id=m,gene_symbol=v['definition']['Gene_symbol'],priority=int(m in priorities),
        panel_status='seed_panel' if has else 'planning_only',sequences=len(has),
        experimental_sequences=sum(n for k,n in c.items() if k.startswith('experimental_')),
        computational_sequences=c['computational'],historical_local_sequences=c['historical_local'],
        unresolved_literature_leads=len(chosen)-len(has),panel_file=f'panels/{m}.faa' if has else '',
        classification_release='pending_marker_specific_benchmark'))
dump('REFERENCE_EVIDENCE_REGISTER.tsv',registry,fields)
dump('REFERENCE_PANEL_STATUS.tsv',status)
print('Reference memberships',sum(x['sequences'] for x in status),'public literature leads',sum(x['unresolved_literature_leads'] for x in status))

import csv
from collections import defaultdict
from common import *

old = ROOT.parent / 'LAB_FM_PIPELINE_P05_REFERENCE_VALIDATION_v001'
print('P05.1 manifest files:', verify_package(old))
rows = list(tsv(old / 'ALL28_REFERENCE_METADATA.tsv'))
seqs = fasta_index(old / 'ALL28_REFERENCE_SEQUENCES.faa')
new = fasta_index(ROOT / 'inputs/new_entities.faa')
cohort = {m: {digest(s) for s in fasta_index(PROD/'results'/m/'P01/unique_proteins.faa').values()}
          for m in sorted({r['marker_id'] for r in rows})}
upgrades = {(r['marker_id'], r['reference_id']):r for r in tsv(ROOT/'config/requalifications.tsv')}
scopes = {}
for row in rows:
    require(digest(seqs[row['blast_id']]) == row['sequence_sha256'], row['blast_id'])
    change = upgrades.pop((row['marker_id'], row['reference_id']), None)
    origin = 'inherited_experimental' if row['evidence_class'].startswith('experimental_') else (
        'database_annotation' if row['evidence_class'].startswith('computational_') else 'insufficient')
    if change:
        row.update({k:v for k,v in change.items() if k in row and k not in ('marker_id','reference_id') and v})
        origin = change['evidence_origin']
    scopes[row['blast_id']] = origin
require(not upgrades, upgrades)
for rec in tsv(ROOT/'config/additions.tsv'):
    m, ref = rec['marker_id'], rec['reference_id']
    key = f'{m}__{ref}'
    seq = new[ref]
    h = digest(seq)
    require(key not in seqs, key)
    seqs[key] = seq
    role = 'differential' if rec['role']=='differential' else 'positive'
    origin = rec['evidence_origin']
    source = rec.get('sequence_source') or f'https://www.rcsb.org/fasta/entry/{ref.split("_")[1]}/display'
    rows.append(dict(rec, blast_id=key, accession=ref, evidence_class='experimental_'+role,
        evidence_tier=origin, sequence_length=len(seq), sequence_sha256=h,
        sequence_source=source, retrieval_date='2026-11-28', exact_cohort_match=int(h in cohort[m]),
        inherited=0, entry_title=ref))
    scopes[key]=origin

panels=defaultdict(dict)
unique={}
for r in rows:
    key=r['blast_id']
    r['P05_2_evidence_origin']=scopes[key]
    panels[r['marker_id']][key]=seqs[key]
    unique[r['sequence_sha256']]=seqs[key]
fields=list(rows[0])
dump('ALL28_FINAL_REFERENCE_METADATA.tsv', ({k:r[k] for k in fields} for r in rows),fields)
save_fasta(ROOT/'ALL28_FINAL_REFERENCE_SEQUENCES.faa',seqs.items())
for marker, seq in panels.items():
    save_fasta(ROOT/'panels'/f'{marker}.faa',seq.items())
save_fasta(ROOT/'inputs/unique_reference_sequences.faa',unique.items())
print(len(rows),len(unique),len(panels))

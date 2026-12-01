import re
from collections import defaultdict
from common import *
for p in (BASE,PROD,P05,M013): print(p.name,verify_package(p))
bio={r['marker_id']:r for r in tsv(P05/'MARKER_BIOCHEMICAL_CONFIG.tsv')}
fam={r['marker_id']:r for r in tsv(P05/'MARKER_FAMILY_CONFIG.tsv')}
require(len(bio)==28 and set(bio)==set(fam),'incomplete inputs')
m13={x['Reference_ID']:x for x in tsv(M013/'ADHE_EXPANDED_REFERENCE_METADATA.tsv')}
cohort_hash={m:{digest(s) for s in fasta_index(PROD/'results'/m/'P01/unique_proteins.faa').values()} for m in bio}
raw={}
for title,seq in fasta(ROOT/'inputs/swissprot_sequences.faa'):
    for entry in re.split(r' >(?=[A-Z0-9])',title):
        key=entry.split()[0]
        org=entry.rsplit('[',1)[1].removesuffix(']')
        raw[key.split('.')[0]]=(key,org,entry,seq)
override={r['accession']:r for r in tsv(ROOT/'config/experimental_assertions.tsv')}
external=fasta_index(ROOT/'inputs/external_entities.faa')
panels=defaultdict(dict)
rows=[]
def add(m,acc,ref,org,role,label,ec,tier,seq,source,literature='',doi='',note='',inherited=0,date='2026-11-28',title=''):
    h=digest(seq)
    require(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq) is not None,f'Invalid sequence: {ref}')
    require(ref not in panels[m],f'Duplicate id {m}/{ref}')
    panels[m][ref]=seq
    polarity='positive' if role in ('positive','alternative_positive') else 'differential' if role.startswith('differential') else 'unqualified'
    evidence_class=(('experimental_' if tier.startswith('experimental') else 'computational_')+polarity
                    if polarity!='unqualified' else 'insufficient_evidence')
    rows.append(dict(marker_id=m,reference_id=ref,blast_id=m+'__'+ref,accession=acc,organism=org,role=role,
        family_label=label,enzyme_EC=ec,evidence_class=evidence_class,evidence_tier=tier,sequence_length=len(seq),
        sequence_sha256=h,sequence_source=source,literature_source=literature,DOI=doi,retrieval_date=date,
        exact_cohort_match=int(h in cohort_hash[m]),inherited=inherited,qualification_note=note,entry_title=title))
for r in tsv(P05/'REFERENCE_EVIDENCE_REGISTER.tsv'):
    if r['panel_state']!='sequence_verified':continue
    m,k=r['marker_id'],r['reference_id']
    seq=fasta_index(P05/'panels'/f'{m}.faa')[k]
    require(digest(seq)==r['sha256'] and len(seq)==int(r['length_aa']),'Inherited mismatch')
    priorrole=r['role']
    if m=='UM021': role='positive' if priorrole=='AdhE' else 'differential'
    elif m=='UM022': role='positive' if k in ('P39451','P00330','LL1403_L55758') else 'differential'
    elif priorrole=='historical_query': role='historical_query'
    else: role='positive' if priorrole.startswith(('positive','dPGM','iPGM')) else 'differential'
    ec=m13[k]['EC_as_reported'] if k in m13 else {
      'P07003':'1.2.5.1','P37689':'5.4.2.12','P62707':'5.4.2.11','A2RIB7':'1.6.3.4'}.get(k,bio[m]['original_EC'])
    if role=='historical_query': ec=ec+' (historical annotation)'
    add(m,r['accession'],k,r['organism'],role,priorrole,ec,r['evidence'],seq,
        r['sequence_source'],r['literature'],r['DOI'],r['qualification_note'],1,r['checked_date'])
for r in tsv(ROOT/'config/selected_controls.tsv'):
    m,a=r['marker_id'],r['accession']
    version,org,title,seq=raw[a]
    override_r=override.get(a,{})
    add(m,'UniProtKB:'+a+';NCBI_protein:'+version,version,org,r['role'],r['family_label'],r['enzyme_EC'],
        override_r.get('tier','computational_annotation'),seq,
        'local NCBI Swiss-Prot snapshot; https://www.ncbi.nlm.nih.gov/protein/'+version,
        override_r.get('source','https://www.uniprot.org/uniprotkb/'+a+'/entry'),override_r.get('DOI',''),
        override_r.get('evidence_scope','Reviewed annotation used as database evidence. Specific experimental activity unqualified in this package.'),title=title)
for r in tsv(ROOT/'config/external_entities.tsv'):
    k=r['accession']
    add(r['marker_id'],k,k,r['organism'],r['role'],r['family_label'],r['enzyme_EC'],r['tier'],external[k],
        r['source'],'https://www.rcsb.org/structure/2NPX',r['DOI'],r['evidence_scope'])
require(set(panels)==set(bio),'Missing panel')
for m,d in sorted(panels.items()):
    save_fasta(ROOT/'panels'/f'{m}.faa',((m+'__'+k,v) for k,v in d.items()))
    require(fasta_index(ROOT/'panels'/f'{m}.faa')=={m+'__'+k:v for k,v in d.items()},'Panel roundtrip')
save_fasta(ROOT/'ALL28_REFERENCE_SEQUENCES.faa',((m+'__'+k,s) for m,d in panels.items() for k,s in d.items()))
dump('ALL28_REFERENCE_METADATA.tsv',rows)
unique={digest(s):s for d in panels.values() for s in d.values()}
save_fasta(ROOT/'inputs/unique_reference_sequences.faa',sorted(unique.items()))
print('reference member / distinct AA / inherited',len(rows),len(unique),sum(r['inherited'] for r in rows))

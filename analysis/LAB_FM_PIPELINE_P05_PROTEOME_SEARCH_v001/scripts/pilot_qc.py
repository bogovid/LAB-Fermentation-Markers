from collections import Counter
from common import *
from search import PILOTS,FIELDS,validate_blast,dataset

report=[]
assert complete(ROOT/'db/_SUCCESS.json')
db=json.loads((ROOT/'db/counts.json').read_text())
cfg,refs=dataset()
for marker in PILOTS:
    d=ROOT/'markers'/marker
    assert all(complete(d/k) for k in ('_SUCCESS.json','_DISCOVERY.json','_PFAM.json'))
    c={r['sha256']:r for r in rows(d/'classifications.tsv')}
    f={h:s for h,s in fasta(d/'candidate_sequences.faa')}
    assert len(c)==len(f) and set(c)==set(f) and all(digest(s)==h for h,s in f.items())
    original_rows=list(rows(PROD/'results'/marker/'P01/loci.tsv'))
    assert all(x['Protein_SHA256'] in c for x in original_rows)
    assert validate_blast(d/'discovery.tsv',refs[marker],db['unique'])==json.loads((d/'summary.json').read_text())['max_subjects_per_query']
    assert (d/'candidate_vs_panel.tsv').is_file()
    replay=d/'discovery_replay.tsv'
    if not replay.exists():
        logcmd(['blastp','-query',str(CAL/'panels'/f'{marker}.faa'),'-db',str(ROOT/'db/cohort'),
            '-seg','yes','-comp_based_stats','2','-evalue','0.001','-num_threads','1',
            '-max_target_seqs',str(db['unique']),'-outfmt','6 '+' '.join(FIELDS)],replay,d/'replay.log')
    assert sorted(replay.read_text().splitlines())==sorted((d/'discovery.tsv').read_text().splitlines()),marker
    supported=[r for r in c.values() if r['classification']=='family_supported']
    assert supported and all(r['evidence']=='E3' and r['specific_function']=='unresolved' for r in supported)
    details=''
    if marker=='UM021':
        prior={r['Protein_SHA256']:r['category'] for r in rows(HOME/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001/ADHE_REVISED_LOCUS_CLASSIFICATION.tsv')}
        assert set(prior)=={r['Protein_SHA256'] for r in original_rows} and len(prior)==393
        assert sum(p=='bifunctional AdhE-like' for p in prior.values())==96
        comparison=[]
        for h,label in sorted(prior.items()):
            r=c[h]
            comparison.append(dict(sha256=h,M01_3_category=label,P05_3_state=r['classification'],GA=r['ordered_GA'],
                reference=r['positive_ref'],positive_bits=r['positive_bits'],differential_bits=r['differential_bits']))
        tsv(d/'M01_3_regression.tsv',list(comparison[0]),comparison)
        counts=Counter((r['M01_3_category'],r['P05_3_state']) for r in comparison)
        tsv(d/'M01_3_regression_summary.tsv',['category','state','AA'],
            (dict(category=a,state=b,AA=n) for (a,b),n in sorted(counts.items())))
        details=f"M01.3 fusion supported {counts['bifunctional AdhE-like','family_supported']}/96"
        assert not any(r['classification']=='family_supported' and
                       not all(a in r['ordered_GA'] for a in ('PF00171','PF00465','PF25137')) for r in c.values())
    if marker=='UM005':
        details=f"{len({r['Protein_SHA256'] for r in original_rows})} original unique; PF00121 architecture"
        assert all('PF00121' in r['ordered_GA'] for r in supported)
    if marker=='UM008':
        families=Counter(r['family'] for r in supported)
        assert set(families)=={'dPGM_EC_5.4.2.11','iPGM_EC_5.4.2.12'},families
        details='; '.join(f'{k} {v}' for k,v in sorted(families.items()))
    report.append(dict(marker_id=marker,QC='PASS',unique=len(c),supported=len(supported),notes=details))
p=ROOT/'logs/pilot_gate.tsv'
tsv(p,list(report[0]),report)
checkpoint(ROOT/'logs/_PILOT_GATE.json',[p,*[ROOT/'markers'/m/'_SUCCESS.json' for m in PILOTS],
    ROOT/'markers/UM021/M01_3_regression.tsv',ROOT/'markers/UM021/M01_3_regression_summary.tsv'])
print(report)

from common import *
from collections import Counter
P=HOME/'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001'
M=HOME/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'
def audit():
    for p in sorted((P/'markers').glob('UM*')):
        for name in ('_SUCCESS.json','_DISCOVERY.json','_PFAM.json'):
            for f,h in json.loads((p/name).read_text()).items():
                assert sha(P/f)==h,(p,f)
    assert len(list((P/'markers').glob('UM*/_SUCCESS.json')))==28
    origins=list(rows(P/'ALL28_ANNOTATION_CONCORDANCE.tsv'))
    states=Counter(r['family_state'] for r in origins)
    assert states=={'supported':13419,'uncertain':701,'nondetection':76}
    assert len({(r['marker_id'],r['Genome_ID']) for r in origins})==len(origins)==14196
    lookup={(r['marker_id'],r['Genome_ID']):r for r in origins}
    loci=list(rows(P/'ALL28_CANDIDATE_CLASSIFICATION.tsv'))
    assert len({(r['marker_id'],r['Protein_ID']) for r in loci})==len(loci)==70082
    orig=[r for r in loci if r['original_candidate']=='1']
    assert len(orig)==26251 and len({r['Protein_ID'] for r in orig})==25250
    extra={r['Protein_ID'] for r in loci if r['original_candidate']=='0' and r['evidence']=='E3'}
    assert len(extra)==2733 and sum(r['evidence']=='E3' for r in orig)==20393
    fba=[r for r in origins if r['marker_id']=='UM004']
    assert Counter(r['family_state'] for r in fba)=={'uncertain':490,'supported':12,'nondetection':5}
    lp=Counter(r['family_state'] for r in origins if r['Species_current']=='Lactiplantibacillus plantarum')
    assert lp=={'supported':11073,'uncertain':435}
    for r in rows(CAL/'FROZEN_REFERENCE_MANIFEST.tsv'):
        assert sha(CAL/r['path'])==r['sha256']
    prior=[r['Genome_ID'] for r in rows(M/'ADHE_BIFUNCTIONAL_NONDETECTIONS.tsv') if r['Species_current']=='Lactiplantibacillus plantarum']
    assert len(prior)==3
    add={('UM025','LABG_0506'):'historical_alsD_correction'} | {('UM021',g):'historical_adhE_priority' for g in prior}
    cohort={r['Genome_ID']:r for r in rows(BASE/'config/cohort.tsv')}
    targets=[]
    for key,r in lookup.items():
        reason=add.get(key,'P05.3_nondetection' if r['family_state']=='nondetection' else '')
        if not reason: continue
        paths={ext:cohort[key[1]][ext+'_WSL_path'] for ext in ('fna','gff','ffn','faa')}
        assert all(Path(p).stat().st_size==int(cohort[key[1]][ext+'_bytes']) for ext,p in paths.items())
        targets.append({k:r[k] for k in ('marker_id','marker','Genome_ID','Accession','Species_current','Genus','family_state')}|
            dict(reason=reason,**paths,**{f'{ext}_sha256':sha(Path(p)) for ext,p in paths.items()}))
    assert len(targets)==80 and sum(r['reason']=='P05.3_nondetection' for r in targets)==76
    tsv(ROOT/'GENOMIC_VALIDATION_TARGETS.tsv',list(targets[0]),targets)
    print('PASS',dict(states),'14196 pairs, 70082 locus associations, 80 genomic targets')
if __name__=='__main__': audit()

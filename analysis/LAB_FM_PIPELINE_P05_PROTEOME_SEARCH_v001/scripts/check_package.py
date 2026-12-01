from collections import Counter,defaultdict
from common import *

def main():
    prev={r['marker_id']:r for r in rows(ROOT/'ALL28_PREVALENCE_COMPARISON.tsv')}
    lp={r['marker_id']:r for r in rows(ROOT/'ALL28_LPLANTARUM_VALIDATION.tsv')}
    assert set(prev)==set(lp) and len(prev)==28
    concordance=list(rows(ROOT/'ALL28_ANNOTATION_CONCORDANCE.tsv'))
    assert len({(r['marker_id'],r['Genome_ID']) for r in concordance})==len(concordance)==28*507
    real={f'{r["marker_id"]}:{r["Genome_ID"]}':r for r in concordance}
    family=list(rows(ROOT/'ALL28_FAMILY_PRESENCE_MATRIX.tsv'))
    function={r['Genome_ID']:r for r in rows(ROOT/'ALL28_FUNCTION_EVIDENCE_MATRIX.tsv')}
    assert len(family)==len(function)==507
    for row in family:
        gid=row['Genome_ID']
        for marker in prev:
            r=real[f'{marker}:{gid}']
            assert row[marker]==r['family_state']
            assert function[gid][marker]==r['function_state'] in ('unresolved','not_evaluable')
    tax_assemblies=Counter()
    tax_E3=Counter()
    for r in rows(ROOT/'ALL28_TAXON_VALIDATION.tsv'):
        key=(r['marker_id'],r['level'])
        tax_assemblies[key]+=int(r['assemblies'])
        tax_E3[key]+=int(r['evidence_E3'])
    supported_by_scenario=Counter()
    for r in rows(ROOT/'ALL28_THRESHOLD_SENSITIVITY.tsv'):
        if r['classification']=='family_supported' and r['scenario']=='baseline':
            supported_by_scenario[r['marker_id']]=int(r['locus_associations'])
    for marker,r in prev.items():
        assert int(r['assemblies'])==507 and int(lp[marker]['assemblies'])==411
        assert sum(int(r[k]) for k in ('family_supported','family_unresolved','no_target_detected'))==507
        assert int(r['evidence_E3'])==supported_by_scenario[marker]
        for level in ('genus','species'):
            assert tax_assemblies[marker,level]==507
            assert tax_E3[marker,level]==int(r['evidence_E3'])
    new_expected=Counter()
    original_expected=Counter()
    observed_keys=set()
    for r in rows(ROOT/'ALL28_CANDIDATE_CLASSIFICATION.tsv'):
        marker=r['marker_id']
        key=(marker,r['Protein_ID'])
        assert key not in observed_keys
        observed_keys.add(key)
        assert r['evidence'] in ('E3','E4','E5') and r['specific_function']=='unresolved'
        if r['original_candidate']=='1':
            original_expected[marker]+=1
        elif r['classification']=='family_supported':
            new_expected[marker]+=1
    for marker,r in prev.items():
        assert new_expected[marker]==int(r['additional_homolog_loci'])
        assert original_expected[marker]==int(r['original_loci'])
    assert all(r['original_candidate']=='0' for r in rows(ROOT/'ALL28_NEW_CANDIDATE_LOCI.tsv'))
    print('PASS 28 marker scopes, 507 assembly matrix rows, 14196 unique concordance rows, '
          'taxonomy and scenario totals, association keys and E3/E4/E5 scope')

if __name__=='__main__':
    main()

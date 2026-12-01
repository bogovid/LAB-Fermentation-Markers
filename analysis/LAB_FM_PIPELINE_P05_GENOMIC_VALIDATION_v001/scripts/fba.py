from common import *
from collections import Counter,defaultdict
P=HOME/'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001'
def main():
    d=P/'markers/UM004'
    c={r['sha256']:r for r in rows(d/'classifications.tsv')}
    domains=defaultdict(list)
    for r in rows(d/'domains.tsv'): domains[r['sha256']].append(r)
    scope={r['accession']:r for r in rows(ROOT/'config/FBA_v002_reference_evidence.tsv')}
    copy=ROOT/'config/FBA_v002.faa'
    copy.write_bytes((CAL/'panels/UM004.faa').read_bytes())
    assert {h.split('__',1)[1] for h,_ in fasta(copy)}==set(scope)
    compare=[]
    for r in rows(P/'ALL28_CANDIDATE_CLASSIFICATION.tsv'):
        if r['marker_id']!='UM004': continue
        h=r['Protein_SHA256']
        ds=domains[h]
        assert r['classification']==c[h]['classification']
        pf=[d for d in ds if d['accession'].startswith('PF01116.')]
        core=max(((int(x['end'])-int(x['start'])+1)/int(r['length']) for x in pf),default=0)
        broad=(core>=.70 and bool(r['positive_ref'] or r['differential_ref']))
        old=r['classification']
        reason='P05.3 criterion retained'
        if old=='conflict' and r['differential_ref'].endswith('P0C8J6.1'):
            reason='shared PF01116 and GatY differential outranks or contests FBP; broad class II only'
        elif old=='partial_or_insufficient':
            reason='no qualifying target comparison and/or incomplete evidence'
        compare.append(dict(marker_id='UM004',Genome_ID=r['Genome_ID'],Protein_ID=r['Protein_ID'],sha256=h,
            original_candidate=r['original_candidate'],P05_3_call=old,FBA_v002_FBP_call=old,
            FBA_v002_broad_class_II='supported' if broad else 'unresolved',
            classII_profile_query_cov=round(core,5),positive_ref=r['positive_ref'],positive_bits=r['positive_bits'],
            differential_ref=r['differential_ref'],differential_bits=r['differential_bits'],ordered_GA=r['ordered_GA'],
            substrates='unresolved',reason=reason))
    tsv(ROOT/'FBA_CLASSIFICATION_COMPARISON.tsv',list(compare[0]),compare)
    cons=[r for r in rows(P/'ALL28_ANNOTATION_CONCORDANCE.tsv') if r['marker_id']=='UM004']
    un={r['Genome_ID'] for r in cons if r['family_state']=='uncertain'}
    by=defaultdict(list)
    for r in compare: by[r['Genome_ID']].append(r)
    gat=lambda g:any(r['P05_3_call']=='conflict' and r['differential_ref'].endswith('P0C8J6.1') for r in by[g])
    sup=lambda g:any(r['FBA_v002_broad_class_II']=='supported' for r in by[g])
    summary=dict(uncertain=len(un),uncertain_with_GatY_conflict=sum(gat(g) for g in un),
        uncertain_without_GatY_conflict=sum(not gat(g) for g in un),
        uncertain_with_broad_classII=sum(sup(g) for g in un),
        lp_uncertain=sum(r['family_state']=='uncertain' and r['Species_current']=='Lactiplantibacillus plantarum' for r in cons),
        target_calls_changed=sum(r['P05_3_call']!=r['FBA_v002_FBP_call'] for r in compare),
        unique_GatY_conflicts=len({r['sha256'] for r in compare if r['P05_3_call']=='conflict' and r['differential_ref'].endswith('P0C8J6.1')}),
        all_broad_classII=sum(sup(r['Genome_ID']) for r in cons))
    (ROOT/'logs/fba_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)
if __name__=='__main__': main()

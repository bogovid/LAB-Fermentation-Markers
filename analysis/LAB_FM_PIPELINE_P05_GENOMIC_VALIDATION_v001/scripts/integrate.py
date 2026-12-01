from collections import defaultdict,Counter
from common import *
P=HOME/'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001'

def main():
    src=list(rows(P/'ALL28_ANNOTATION_CONCORDANCE.tsv'))
    tg={(r['marker_id'],r['Genome_ID']):r for r in rows(ROOT/'GENOMIC_VALIDATION_TARGETS.tsv')}
    hs=defaultdict(list)
    for r in rows(ROOT/'GENOMIC_HIT_CLASSIFICATION.tsv'):
        hs[r['marker_id'],r['Genome_ID']].append(r)
    splits=defaultdict(list)
    for r in rows(ROOT/'GENOMIC_SPLIT_HIT_REVIEW.tsv'):
        splits[r['marker_id'],r['Genome_ID']].append(r)
    fb=defaultdict(list)
    for r in rows(ROOT/'FBA_CLASSIFICATION_COMPARISON.tsv'):
        fb[r['Genome_ID']].append(r)
    integrated=[]
    for r in src:
        key=r['marker_id'],r['Genome_ID']
        target=tg.get(key,{})
        evidence=Counter(h['evidence'] for h in hs[key])
        baseline=r['family_state']
        final=baseline
        call='not_targeted'
        e3_coords={}
        if target:
            if evidence['E3']: final='supported'
            elif evidence['E4'] or splits[key]:
                final='supported' if baseline=='supported' else 'uncertain'
            call='genomic_E3' if evidence['E3'] else 'genomic_E4' if evidence['E4'] else 'no_qualifying_target_hit'
            for q in hs[key]:
                if q['evidence']=='E3':
                    region=(q['sseqid'],q['strand'],q['ORF_start'],q['ORF_end'],q['best_locus'])
                    e3_coords[region]=None
        broad=''
        if key[0]=='UM004':
            broad='supported' if any(x['FBA_v002_broad_class_II']=='supported' for x in fb[key[1]]) else 'unresolved'
        function='unresolved' if final in ('supported','uncertain') else 'not_evaluable'
        ev={'supported':'E3','uncertain':'E4','nondetection':'E5'}[final]
        e3_details=';'.join(':'.join(region) for region in sorted(e3_coords))
        finalrow=r|dict(genomic_target_reason=target.get('reason',''),genomic_summary=call,
            genomic_HSP=len(hs[key]),genomic_E3_HSP=evidence['E3'],genomic_E4_HSP=evidence['E4'],
            genomic_E5_HSP=evidence['E5'],genomic_E3_distinct_regions=len(e3_coords),
            genomic_E3_coordinates=e3_details,possible_frame_change_pairs=len(splits[key]),
            FBA_broad_class_II=broad,final_family_state=final,final_function_state=function,final_evidence_level=ev)
        integrated.append(finalrow)
        assert (baseline==final) or bool(target)
    assert len(integrated)==14196 and len({(r['marker_id'],r['Genome_ID']) for r in integrated})==len(integrated)
    tsv(ROOT/'ALL28_INTEGRATED_EVIDENCE.tsv',list(integrated[0]),integrated)
    uncertain=[r for r in integrated if r['final_family_state']!='supported' or r['possible_frame_change_pairs']>0]
    tsv(ROOT/'ALL28_REMAINING_UNCERTAINTY.tsv',list(integrated[0]),uncertain)
    marker_ids=sorted({r['marker_id'] for r in integrated})
    inventory={}
    family=defaultdict(dict)
    funcs=defaultdict(dict)
    for r in integrated:
        g=r['Genome_ID']
        inventory[g]={k:r[k] for k in ('Genome_ID','Accession','Species_current','Genus')}
        family[g][r['marker_id']]=r['final_family_state']
        funcs[g][r['marker_id']]=r['final_function_state']
    fields=list(next(iter(inventory.values())))+marker_ids
    tsv(ROOT/'ALL28_REVISED_FAMILY_MATRIX.tsv',fields,(r|family[g] for g,r in sorted(inventory.items())))
    tsv(ROOT/'ALL28_FUNCTION_EVIDENCE_MATRIX.tsv',fields,(r|funcs[g] for g,r in sorted(inventory.items())))
    group=defaultdict(list)
    for r in integrated:
        spec=r['Species_current']
        for level,taxon in [('all','all'),('species',spec),('genus',r['Genus']),
                ('cohort','L. plantarum' if spec=='Lactiplantibacillus plantarum' else 'other assemblies')]:
            group[r['marker_id'],r['marker'],level,taxon].append(r)
    summaries=[]
    for (m,g,level,taxon),data in sorted(group.items()):
        after=Counter(r['final_family_state'] for r in data)
        before=Counter(r['family_state'] for r in data)
        assert sum(after.values())==len(data)
        summaries.append(dict(marker_id=m,marker=g,level=level,taxon=taxon,assemblies=len(data),
            original_positive=sum(int(r['original_positive']) for r in data),P05_3_supported=before['supported'],
            final_supported=after['supported'],final_uncertain=after['uncertain'],final_nondetection=after['nondetection'],
            genomic_E3_pairs=sum(int(r['genomic_E3_distinct_regions'])>0 for r in data),
            final_supported_pct=round(100*after['supported']/len(data),4)))
    all_=[r for r in summaries if r['level']=='all']
    lp=[r for r in summaries if r['level']=='cohort' and r['taxon']=='L. plantarum']
    assert len(all_)==len(lp)==28
    assert all(r['assemblies']==507 for r in all_) and all(r['assemblies']==411 for r in lp)
    tsv(ROOT/'ALL28_FINAL_PREVALENCE.tsv',list(all_[0]),all_)
    tsv(ROOT/'ALL28_LPLANTARUM_FINAL_SUMMARY.tsv',list(lp[0]),lp)
    tsv(ROOT/'ALL28_FINAL_TAXON_SUMMARY.tsv',list(all_[0]),(r for r in summaries if r['level']!='all'))
    target_all=[r for r in integrated if r['genomic_target_reason']]
    tsv(ROOT/'GENOMIC_TARGET_OUTCOMES.tsv',list(integrated[0]),target_all)
    assert {r['final_function_state'] for r in integrated}<={'unresolved','not_evaluable'}
    assert len(target_all)==len(tg)==80
    out=dict(integrated_pairs=len(integrated),final_states=dict(Counter(r['final_family_state'] for r in integrated)),
        targeted=80,target_statuses=dict(Counter(r['genomic_summary'] for r in target_all)),
        prior_76_outcomes=dict(Counter(r['final_family_state'] for r in target_all if r['genomic_target_reason']=='P05.3_nondetection')),
        existing_CDS_E3_target_pairs=sum(r['genomic_E3_distinct_regions']>0 for r in target_all),
        split_pairs=sum(r['possible_frame_change_pairs']>0 for r in target_all),
        changed_family_states=sum(r['family_state']!=r['final_family_state'] for r in integrated),
        Lplantarum_states=dict(Counter(r['final_family_state'] for r in integrated if r['Species_current']=='Lactiplantibacillus plantarum')))
    (ROOT/'logs/integrated_counts.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS',out)
if __name__=='__main__': main()

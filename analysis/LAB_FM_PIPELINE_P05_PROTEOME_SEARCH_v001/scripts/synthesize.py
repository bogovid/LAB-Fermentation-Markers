from collections import Counter,defaultdict
from contextlib import ExitStack
from common import *
from search import FIELDS,dataset

def main():
    assert complete(ROOT/'logs/_PILOT_GATE.json')
    cfg,refs=dataset()
    cohort={r['Genome_ID']:r for r in rows(ROOT/'PROTEOME_DATABASE_MANIFEST.tsv')}
    assert len(cfg)==28 and len(cohort)==507
    groups={('all','all'):set(cohort)}
    for gid,g in cohort.items():
        for level,name in [('species',g['Species_current']),('genus',g['Genus'])]:
            groups.setdefault((level,name),set()).add(gid)
    lp=('species','Lactiplantibacillus plantarum')
    assert len(groups[lp])==411
    names={r['marker_id']:r['gene_symbol'] for r in rows(ROOT/'config/ALL28_DUAL_READINESS.tsv')}
    prior_adhe={r['Protein_SHA256']:r for r in rows(HOME/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'/
        'ADHE_REVISED_LOCUS_CLASSIFICATION.tsv')}
    class_by_hash=defaultdict(dict)
    for m in sorted(cfg):
        d=ROOT/'markers'/m
        assert all(complete(d/x) for x in ('_SUCCESS.json','_DISCOVERY.json','_PFAM.json')),m
        for r in rows(d/'classifications.tsv'):
            class_by_hash[r['sha256']][m]=r
    mapped=defaultdict(list)
    for r in rows(ROOT/'db/protein_loci.tsv'):
        if r['Protein_SHA256'] in class_by_hash:
            mapped[r['Protein_SHA256']].append(r)
    assert set(class_by_hash)==set(mapped)
    by_marker=defaultdict(dict)
    for h,cs in class_by_hash.items():
        for m,c in cs.items():
            by_marker[m][h]=c

    def make(stack,name,cols):
        out=stack.enter_context((ROOT/(name+'.tsv')).open('w',newline=''))
        w=csv.DictWriter(out,cols.split(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        return w

    with ExitStack() as stack:
        cols=('marker_id marker Genome_ID Accession Species_current Genus Protein_ID locus_tag '
              'Protein_SHA256 length original_candidate detection independent_discovery sources classification '
              'evidence family specific_function positive_ref positive_bits differential_ref differential_bits '
              'ordered_GA Pfam_source differential_family length_outside_reference_range historical_adhE_partial relaxed strict')
        classes=make(stack,'ALL28_CANDIDATE_CLASSIFICATION',cols)
        new=make(stack,'ALL28_NEW_CANDIDATE_LOCI',cols)
        unresolved=make(stack,'ALL28_UNRESOLVED_CASES',cols)
        raw=make(stack,'ALL28_INDEPENDENT_SEARCH_HITS','marker_id marker reference_role reference_family '
                 +' '.join(FIELDS)+' reference_coverage proteome_coverage proteome_loci')
        genomecols=('marker_id marker Genome_ID Accession Species_current Genus original_positive original_loci '
            'original_supported original_conflict original_unresolved original_without_support additional_homologs '
            'new_unresolved family_supported_loci evidence_E3 evidence_E4 evidence_E5 family_state function_state families')
        conc=make(stack,'ALL28_ANNOTATION_CONCORDANCE',genomecols)
        none=make(stack,'ALL28_REMAINING_NONDETECTIONS',genomecols)
        matrixfields='Genome_ID Accession Species_current Genus '+' '.join(sorted(cfg))
        fm=make(stack,'ALL28_FAMILY_PRESENCE_MATRIX',matrixfields)
        rm=make(stack,'ALL28_FUNCTION_EVIDENCE_MATRIX',matrixfields)
        groupcols=('marker_id marker level taxon assemblies original_positive family_supported '
                   'family_unresolved no_target_detected additional_homolog_assemblies original_negative_now_supported original_positive_without_family_support original_loci '
                   'original_supported_loci original_conflict_loci original_unresolved_loci '
                   'original_without_support_loci additional_homolog_loci evidence_E3 evidence_E4 evidence_E5 '
                   'original_prevalence_pct supported_prevalence_pct possible_upper_prevalence_pct')
        allwriter=make(stack,'ALL28_PREVALENCE_COMPARISON',groupcols)
        lpwriter=make(stack,'ALL28_LPLANTARUM_VALIDATION',groupcols)
        taxwriter=make(stack,'ALL28_TAXON_VALIDATION',groupcols)
        familywriter=make(stack,'ALL28_FAMILY_TAXON_EVIDENCE',
            'marker_id marker level taxon family family_basis evidence loci unique_sequences assemblies_with_evidence denominator')
        sensitivity=make(stack,'ALL28_THRESHOLD_SENSITIVITY',
            'marker_id marker scenario classification unique_sequences locus_associations assemblies')
        runtime=make(stack,'PRODUCTION_RUNTIME','stage marker_id seconds_peak_wall peak_RSS_KiB output_bytes QC')
        full_matrix={gid:{} for gid in cohort}
        func_matrix={gid:{} for gid in cohort}
        global_counts=Counter()
        loci_by_type=defaultdict(set)

        for marker in sorted(cfg):
            d=ROOT/'markers'/marker
            gene=names[marker]
            origins={r['Locus_ID']:r for r in rows(PROD/'results'/marker/'P01/loci.tsv')}
            osigns={r['Genome_ID']:r for r in rows(PROD/'results'/marker/'P01/genome_calls.tsv')}
            assert set(osigns)==set(cohort)
            old_seen=set()
            by_genome=defaultdict(list)
            scenarios=defaultdict(lambda:dict(loci=0,assemblies=set(),seqs=set()))
            gf=defaultdict(list)
            for h,c in by_marker[marker].items():
                independent=any(src!='original_audit' for src in c['sources'].split(';'))
                for member in mapped[h]:
                    gid,protein=member['Genome_ID'],member['Protein_ID']
                    prev=origins.get(protein)
                    if prev:
                        old_seen.add(protein)
                        assert prev['Protein_SHA256']==h,(marker,protein)
                    if not prev and not independent:
                        continue
                    g=cohort[gid]
                    result={k:c[k] for k in ('length','sources','classification','evidence','family','specific_function',
                        'positive_ref','positive_bits','differential_ref','differential_bits','ordered_GA','Pfam_source','relaxed','strict')}
                    result.update(marker_id=marker,marker=gene,Genome_ID=gid,Accession=g['Accession'],
                        Species_current=g['Species_current'],Genus=g['Genus'],Protein_ID=protein,locus_tag=member['locus_tag'],
                        Protein_SHA256=h,original_candidate=int(bool(prev)),detection=prev['detection'] if prev else '',
                        independent_discovery=int(independent))
                    diff=refs[marker].get(c['differential_ref'],{})
                    applicable=[rule for rule in cfg[marker] if rule['family'] in c['family'].split(';')] or cfg[marker]
                    outside=not any(int(r['min_reference_length'])<=int(c['length'])<=int(r['max_reference_length']) for r in applicable)
                    result.update(differential_family=diff.get('family_label',''),
                        length_outside_reference_range=int(outside),
                        historical_adhE_partial=prior_adhe.get(h,{}).get('possible_partial','') if marker=='UM021' else '')
                    ct=result['classification']
                    if ct=='family_supported':
                        assert independent and result['evidence']=='E3'
                    if result['family']:
                        family,basis=result['family'],'target_profile'
                    elif result['differential_family']:
                        family,basis=result['differential_family'],'differential_reference'
                    else:
                        family,basis='unassigned','unresolved'
                    gf[family,basis,result['evidence']].append((gid,h))
                    classes.writerow(result)
                    if not prev:
                        new.writerow(result)
                        loci_by_type['new_candidate'].add(protein)
                        if ct=='family_supported':
                            loci_by_type['additional_supported'].add(protein)
                    if ct in ('conflict','partial_or_insufficient') or result['historical_adhE_partial']=='1':
                        unresolved.writerow(result)
                    loci_by_type['any'].add(protein)
                    if prev:
                        loci_by_type['original'].add(protein)
                    global_counts['candidate_associations']+=1
                    by_genome[gid].append(result)
                    for scenario,decision in [('baseline',ct),('relaxed',c['relaxed']),('strict',c['strict'])]:
                        a=scenarios[scenario,decision]
                        a['loci']+=1
                        a['assemblies'].add(gid)
                        a['seqs'].add(h)
            assert old_seen==set(origins),marker
            for (scenario,decision),a in sorted(scenarios.items()):
                sensitivity.writerow(dict(marker_id=marker,marker=gene,scenario=scenario,classification=decision,
                    unique_sequences=len(a['seqs']),locus_associations=a['loci'],assemblies=len(a['assemblies'])))
            from search import blast_rows
            for r in blast_rows(d/'discovery.tsv'):
                reference=refs[marker][r['qseqid']]
                k=r['sseqid']
                # The entire BLAST database is covered by the locus map. For hits outside
                # candidate retention the multiplicity is loaded from the database index below.
                raw.writerow(dict(r,marker_id=marker,marker=gene,reference_role=reference['family_role'],
                    reference_family=reference['family_label'],reference_coverage=coverage(r,'q'),
                    proteome_coverage=coverage(r,'s'),proteome_loci=multiplicity[k]))
            genome_records={}
            for gid,g in cohort.items():
                gs=by_genome[gid]
                prev=Counter(x['classification'] for x in gs if x['original_candidate'])
                added=Counter(x['classification'] for x in gs if not x['original_candidate'])
                old=int(osigns[gid]['original_call'])
                assert bool(sum(prev.values()))==bool(old),(marker,gid)
                total=prev+added
                good=total['family_supported']
                unclear=total['conflict']+total['partial_or_insufficient']
                family='supported' if good else 'uncertain' if unclear else 'nondetection'
                funcs='unresolved' if good or unclear else 'not_evaluable'
                ev=Counter(x['evidence'] for x in gs)
                rec=dict(marker_id=marker,marker=gene,Genome_ID=gid,Accession=g['Accession'],Species_current=g['Species_current'],
                    Genus=g['Genus'],original_positive=old,original_loci=sum(prev.values()),original_supported=prev['family_supported'],
                    original_conflict=prev['conflict'],original_unresolved=prev['partial_or_insufficient'],
                    original_without_support=prev['unsupported']+prev['differential_only'],additional_homologs=added['family_supported'],
                    new_unresolved=added['partial_or_insufficient']+added['conflict'],family_supported_loci=good,
                    evidence_E3=ev['E3'],evidence_E4=ev['E4'],evidence_E5=ev['E5'],family_state=family,function_state=funcs,
                    families=';'.join(sorted({x['family'] for x in gs if x['classification']=='family_supported'})))
                genome_records[gid]=rec
                full_matrix[gid][marker]=family
                func_matrix[gid][marker]=funcs
                conc.writerow(rec)
                if family!='supported':
                    none.writerow(rec)
            for key,gids in sorted(groups.items()):
                summary=prevalence(marker,gene,key,[genome_records[g] for g in gids])
                if key==('all','all'):
                    allwriter.writerow(summary)
                    for k in ('original_loci','original_supported_loci','original_conflict_loci','original_unresolved_loci',
                              'original_without_support_loci','additional_homolog_loci','original_positive','family_supported',
                              'family_unresolved','no_target_detected','original_negative_now_supported','original_positive_without_family_support'):
                        global_counts[k]+=summary[k]
                else:
                    taxwriter.writerow(summary)
                    if key==lp:
                        lpwriter.writerow(summary)
                for (fam,basis,evidence),members in sorted(gf.items()):
                    subset=[(gid,h) for gid,h in members if gid in gids]
                    if subset:
                        familywriter.writerow(dict(marker_id=marker,marker=gene,level=key[0],taxon=key[1],family=fam,
                            family_basis=basis,evidence=evidence,loci=len(subset),unique_sequences=len({h for _,h in subset}),
                            assemblies_with_evidence=len({gid for gid,_ in subset}),denominator=len(gids)))
            runtime.writerow(timing(marker,marker,sum(p.stat().st_size for p in d.iterdir() if p.is_file())))
        for gid,g in cohort.items():
            info={k:g[k] for k in ('Genome_ID','Accession','Species_current','Genus')}
            fm.writerow(info|full_matrix[gid])
            rm.writerow(info|func_matrix[gid])
        runtime.writerow(timing('database','',sum(p.stat().st_size for p in (ROOT/'db').glob('*') if p.is_file())))
    assert len(loci_by_type['original'])==25250,len(loci_by_type['original'])
    assert sum(global_counts[k] for k in ('family_supported','family_unresolved','no_target_detected'))==28*507
    old_summary=list(rows(PROD/'ALL28_MARKER_SUMMARY.tsv'))
    assert global_counts['original_loci']==sum(int(r['candidate_loci']) for r in old_summary)
    for k,seq in loci_by_type.items():
        global_counts[k+'_unique_loci']=len(seq)
    (ROOT/'logs/global_counts.json').write_text(json.dumps(global_counts,indent=2)+'\n')
    print(global_counts)

def coverage(r,side):
    return f'{(int(r[side+"end"])-int(r[side+"start"])+1)/int(r[side+"len"]):.6f}'

def timing(stage,marker,size):
    records=sorted((ROOT/'logs').glob(f'{stage}.*time'))
    assert records,stage
    seconds=mem=0
    for record in records:
        x=record.read_text().splitlines()
        times=next(t.rsplit('): ',1)[1] for t in x if 'Elapsed (wall clock)' in t).split(':')
        seconds+=sum(float(t)*60**i for i,t in enumerate(reversed(times)))
        mem=max(mem,next(int(t.rsplit(': ',1)[1]) for t in x if 'Maximum resident' in t))
    return dict(stage=stage,marker_id=marker,seconds_peak_wall=seconds,peak_RSS_KiB=mem,output_bytes=size,QC='PASS')

def prevalence(marker,gene,key,records):
    n=len(records)
    positives=sum(r['family_state']=='supported' for r in records)
    uncertain=sum(r['family_state']=='uncertain' for r in records)
    d=dict(marker_id=marker,marker=gene,level=key[0],taxon=key[1],assemblies=n,
        original_positive=sum(r['original_positive'] for r in records),family_supported=positives,
        family_unresolved=uncertain,no_target_detected=n-positives-uncertain,
        additional_homolog_assemblies=sum(r['additional_homologs']>0 for r in records),
        original_negative_now_supported=sum(not r['original_positive'] and r['family_state']=='supported' for r in records),
        original_positive_without_family_support=sum(r['original_positive'] and r['family_state']!='supported' for r in records))
    for field in ('original_loci','original_supported','original_conflict','original_unresolved','original_without_support',
                  'additional_homologs','evidence_E3','evidence_E4','evidence_E5'):
        output={'additional_homologs':'additional_homolog_loci'}.get(field,field+'_loci' if field not in
            {'original_loci','evidence_E3','evidence_E4','evidence_E5'} else field)
        d[output]=sum(r[field] for r in records)
    d.update(original_prevalence_pct=f"{100*d['original_positive']/n:.4f}",supported_prevalence_pct=f'{100*positives/n:.4f}',
        possible_upper_prevalence_pct=f'{100*(positives+uncertain)/n:.4f}')
    return d

if __name__=='__main__':
    multiplicity=Counter(r['Protein_SHA256'] for r in rows(ROOT/'db/protein_loci.tsv'))
    main()

from collections import Counter
from common import *
from search import dataset,matches
from check_package import main as check_package
from synthesize import timing

def main():
    check_package()
    cfg,_=dataset()
    db=json.loads((ROOT/'db/counts.json').read_text())
    counts=json.loads((ROOT/'logs/global_counts.json').read_text())
    p={r['marker_id']:r for r in rows(ROOT/'ALL28_PREVALENCE_COMPARISON.tsv')}
    lp={r['marker_id']:r for r in rows(ROOT/'ALL28_LPLANTARUM_VALIDATION.tsv')}
    assert set(p)==set(lp)==set(cfg) and len(p)==28
    frozen={r['marker_id']:r for r in rows(ROOT/'config/ALL28_DUAL_READINESS.tsv')}
    status=[]
    totals=Counter()
    for marker in sorted(cfg):
        d=ROOT/'markers'/marker
        metrics=json.loads((d/'summary.json').read_text())
        classifications=list(rows(d/'classifications.tsv'))
        assert metrics['sequences']==len(classifications)
        assert metrics['database_targets']==db['unique']
        assert all(r['evidence'] in {'E3','E4','E5'} for r in classifications)
        assert all(r['specific_function']=='unresolved' for r in classifications)
        for key in ('blast_HSP','targeted_GA_sequences','Pfam_fresh','sequences'):
            totals[key]+=metrics[key]
        totals['cache_sequences']+=metrics['sequences']-metrics['Pfam_fresh']
        flags=0
        for r in classifications:
            if 'whole_proteome_GA_core' not in r['sources']:
                continue
            ds=[(part.split(':')[0],) for part in r['ordered_GA'].split(';') if part]
            if not any(matches(ds,f['ordered_GA']) for f in cfg[marker]):
                assert r['classification']=='conflict'
                flags+=1
        totals['profile_discrepancies']+=flags
        status.append(dict(marker_id=marker,marker=p[marker]['marker'],QC='PASS',
            assemblies=db['assemblies'],family_readiness=frozen[marker]['FAMILY_DETECTION_READINESS'],
            function_readiness=frozen[marker]['SPECIFIC_FUNCTION_READINESS'],original_positive=p[marker]['original_positive'],
            family_supported=p[marker]['family_supported'],uncertain=p[marker]['family_unresolved'],
            nondetection=p[marker]['no_target_detected'],new_E3_loci=p[marker]['additional_homolog_loci'],
            L_plantarum_supported=lp[marker]['family_supported'],L_plantarum_uncertain=lp[marker]['family_unresolved'],
            profile_discrepancies=flags,max_targets_observed=metrics['max_subjects_per_query'],
            full_database_target_limit=metrics['database_targets']))
    tsv(ROOT/'MARKER_QC_STATUS.tsv',list(status[0]),status)
    assert len(list(rows(ROOT/'ALL28_ANNOTATION_CONCORDANCE.tsv')))==507*28
    for matrix in ('FAMILY_PRESENCE','FUNCTION_EVIDENCE'):
        ms=list(rows(ROOT/f'ALL28_{matrix}_MATRIX.tsv'))
        assert len(ms)==507 and len(ms[0])==32
    validations=list(rows(ROOT/'logs/pilot_gate.tsv'))
    lines=[
        '# P05.3 — globalni QC',
        '',
        '**PASS.** Kompletno izvršeno 28 markera nakon tri uspešna pilota.',
        '',
        'Provereni su svi ulazni SHA-256 manifesti, zamrznuti P05.2 kriterijumi, FAA cache i Pfam-A model i indeksi.',
        'Sva tri pilot BLASTP prolaza reprodukovana su sa jednom niti i identičnim skupom HSP redova.',
        'Svaki produkcioni BLAST imao je kapacitet za svih 310.651 različitih subjekata.',
        'Svi originalni proteinski lokusi povezani su sa bazom po lokusu i AA SHA-256.',
        '',
        '## Pilot validacija',
        '',
    ]
    lines.extend(f"- {r['marker_id']} {r['QC']} · {r['unique']} kandidatskih AA · {r['supported']} E3 AA · {r['notes']}"
                 for r in validations)
    lines.extend([
        '',
        'Jedan prethodno označen mogući AdhE fragment prolazi zamrznuta pravila porodice. '
        'Istorijska zastavica je sačuvana u klasifikaciji i tabeli prioriteta za razrešavanje.',
        '',
        '## Numerički pregled',
        '',
        '| Mera | Broj |',
        '|---|---:|',
    ])
    labels={
        'original_loci':'Originalne marker–lokus asocijacije',
        'original_unique_loci':'Originalni jedinstveni lokusi',
        'candidate_associations':'Sve auditne i nezavisno otkrivene marker–lokus asocijacije',
        'any_unique_loci':'Jedinstveni lokusi u inventaru kandidata',
        'original_supported_loci':'Originalne E3 marker–lokus asocijacije',
        'original_conflict_loci':'Originalne konfliktne marker–lokus asocijacije',
        'original_unresolved_loci':'Originalne parcijalne ili nedovoljno potkrepljene asocijacije',
        'original_without_support_loci':'Originalne asocijacije bez ciljne podrške ili samo sa diferencijalnim pogotkom',
        'additional_homolog_loci':'Dodatne E3 marker–lokus asocijacije',
        'additional_supported_unique_loci':'Jedinstveni lokusi među dodatnim E3 asocijacijama',
        'original_positive':'Originalni pozitivni marker–sklapanje parovi',
        'family_supported':'Podržani marker–sklapanje parovi',
        'family_unresolved':'Neizvesni marker–sklapanje parovi',
        'no_target_detected':'Nedetektovani marker–sklapanje parovi',
        'original_negative_now_supported':'Podržani parovi iz originalnih nedetekcija',
        'original_positive_without_family_support':'Originalni pozitivni parovi bez E3 podrške',
        'blast_HSP':'BLAST HSP u pretrazi kompletne baze',
        'Pfam_fresh':'Novi puni Pfam skenovi prema jedinstvenom nizu',
        'cache_sequences':'Ponovno korišćene domenske arhitekture, zbir po markerima',
        'profile_discrepancies':'Neslaganja ciljanog i punog GA profila, sačuvana kao konflikt',
    }
    lines.extend(f'| {title} | {(counts|totals).get(k,0)} |' for k,title in labels.items())
    time_path=ROOT/'PRODUCTION_RUNTIME.tsv'
    timings=[t for t in rows(time_path) if t['stage']!='synthesis']
    output_bytes=sum(p.stat().st_size for p in ROOT.glob('ALL28_*.tsv'))
    timings.append(timing('synthesis','',output_bytes))
    tsv(time_path,list(timings[0]),timings)
    max_rss=max(int(t['peak_RSS_KiB']) for t in timings)
    sum_elapsed=sum(float(t['seconds_peak_wall']) for t in timings)
    max_returned=max(int(r['max_targets_observed']) for r in status)
    lines.extend([
        '',
        f'Zbir zabeleženih trajanja je {sum_elapsed:.2f} s, uz najveći navedeni RSS {max_rss} KiB. '
        f'Najveći zabeleženi broj BLAST subjekata po upitu je {max_returned}.',
        '',
        'Klasifikacija je ograničena na proteinsku porodicu. Svi specifični funkcionalni pozivi ostali su nerešeni.',
        'E1 i E2 nisu dodeljeni. H₂O i H₂O₂ za NoxE ostaju nerazrešeni.',
        'Nedetekcija se odnosi na ovu pretragu prevedenih Prokka zapisa.',
        'Cele genomske sekvence, TBLASTN, filogenija i strukturni alati nisu korišćeni.',
        '',
        'Prvi kontroler je završio svih 28 markera, a zatim stao pri prelazu na sintezu zbog izmene aktivne pokretačke skripte. '
        'Ponovno pokretanje stabilne skripte verifikovalo je svih 28 kontrolnih tačaka i kompletiralo sintezu. '
        'Detalji su u logs/resume_incident.txt.',
        '',
        'Zabeleženo trajanje UM021 u tabeli je merenje ponovne klasifikacije sa ponovo upotrebljenim '
        'BLAST i Pfam kontrolnim tačkama. Prvo merenje ukupnog vremena UM021 nije sačuvano.',
    ])
    (ROOT/'P05_3_GLOBAL_QC_REPORT.md').write_text('\n'.join(lines)+'\n')
    print('PASS',totals)

if __name__=='__main__':
    main()

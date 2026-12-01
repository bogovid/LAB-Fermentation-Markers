from collections import Counter,defaultdict
from common import ROOT,BASE,MARKERS,HISTORY,STAGES,check,stage_dir,marker_qc,tsv,write,runtime_rows,sha

locus_keys=set()
markers_by_locus=defaultdict(set)
sequence_hashes=set()
distinct_cds=set()
associations,catalog_associations=0,0
disc,seq_summary,domains,copy,plant,tax,cds_out,neg,priorities=[],[],[],[],[],[],[],[],[]
markers=[]
for marker,m in MARKERS.items():
    p1,p2,p3,p4=(stage_dir(marker,s) for s in STAGES)
    label=dict(marker_id=marker,gene_symbol=m['definition']['Gene_symbol'])
    summary=marker_qc(marker,pilot=marker in ('UM025','UM026'))
    calls=list(tsv(p1/'genome_calls.tsv'))
    locus=list(tsv(p1/'loci.tsv'))
    seqs={r['Protein_ID']:r['Protein_SHA256'] for r in locus}
    arch={x['Protein_ID']:x['architecture'] for x in tsv(p2/'architectures.tsv')}
    source_counts=Counter(x['detection'] for x in locus)
    hist=HISTORY[marker]
    for k,prev in [('gene_only','Original_gene_only_rows'),('EC_only','Original_EC_only_rows'),
                   ('gene_plus_EC','Original_gene_plus_EC_rows')]:
        a=sum(len(r['GC_ids'].split(';')) for r in locus if r['detection']==k)
        # In this frozen catalogue multi-GC entries share identical criteria.
        check(a==int(hist[prev]),f'{marker} {k} prior GC assignment count mismatch')
    lpd=next(r for r in tsv(p3/'cohort_taxon_statistics.tsv') if r['rank']=='cohort' and r['scope']=='L_plantarum')
    check(int(lpd['positive'])==int(hist['Revision_present_L_plantarum_411']),f'{marker}: L. plantarum historical count mismatch')
    check(sum(int(x['original_call']) for x in calls if x['Study_group']=='core_LAB')
          + int(marker=='UM025')==int(hist['Revision_present_core_LAB_486']),f'{marker}: historical core row mismatch')
    for row in locus:
        key=(row['Genome_ID'],row['locus_tag'])
        locus_keys.add(key)
        markers_by_locus[key].add(marker)
        sequence_hashes.add(row['Protein_SHA256'])
        catalog_associations+=len(row['GC_ids'].split(';'))
    associations+=len(locus)
    summary|=dict(negative=507-summary['positive'],gene_only_loci=source_counts['gene_only'],EC_only_loci=source_counts['EC_only'],
                  gene_plus_EC_loci=source_counts['gene_plus_EC'],
                  GC_locus_associations=sum(len(r['GC_ids'].split(';')) for r in locus),
                  discordant_positive_genomes=sum(int(r['disjoint_nonempty']) for r in calls))
    markers.append(summary)
    for scope,g in [('all',calls),('L_plantarum',[x for x in calls if x['Species_current']=='Lactiplantibacillus plantarum']),
                    ('other',[x for x in calls if x['Species_current']!='Lactiplantibacillus plantarum'])]:
        disc.append(label|dict(scope=scope,genomes=len(g),positive=sum(int(r['original_call']) for r in g),
            gene_rule_positive=sum(int(r['gene_positive']) for r in g),EC_rule_positive=sum(int(r['EC_positive']) for r in g),
            both_same_locus=sum(int(r['same_locus']) for r in g),discordant_disjoint_nonempty=sum(int(r['disjoint_nonempty']) for r in g),
            different_locus_sets=sum(int(r['different_sets']) for r in g),gene_only_loci=sum(int(r['gene_only']) for r in g),
            EC_only_loci=sum(int(r['EC_only']) for r in g),gene_plus_EC_loci=sum(int(r['gene_plus_EC']) for r in g)))
    groups=defaultdict(set)
    singles=defaultdict(set)
    for r in tsv(p2/'sequence_groups.tsv'):
        key=r['identity_pct'],r['min_bidirectional_coverage_pct']
        groups[key].add(r['group_id'])
        if r['group_sequences']=='1': singles[key].add(r['group_id'])
    lens=[int(r['protein_aa']) for r in locus]
    for (ident,cov),ids in sorted(groups.items(),key=lambda item:tuple(map(float,item[0]))):
        seq_summary.append(label|dict(unique_sequences=len(seqs),candidate_loci=len(locus),
                        min_aa=min(lens),max_aa=max(lens),identity_pct=ident,min_bidirectional_coverage_pct=cov,
                        groups=len(ids),singleton_groups=len(singles[ident,cov])))
    domains.extend(label|r for r in tsv(p3/'domain_distribution.tsv'))
    copy.extend(label|r for r in tsv(p3/'copy_number_distribution.tsv'))
    tax.extend(label|r for r in tsv(p3/'cohort_taxon_statistics.tsv'))
    plant.append(label|lpd)
    neg.extend(label|r for r in tsv(p1/'negative_genomes.tsv'))
    priorities.extend(label|r for r in tsv(p4/'validation_priorities.tsv'))
    byprotein=defaultdict(list)
    for r in tsv(p4/'CDS_locus_map.tsv'):
        byprotein[r['Protein_ID']].append(r)
        distinct_cds.add(r['CDS_SHA256'])
    for key,g in sorted(byprotein.items()):
        hashes={r['CDS_SHA256'] for r in g}
        verified={r['CDS_SHA256'] for r in g if r['translation_matches_FAA']=='1'}
        cds_out.append(label|dict(Protein_ID=key,Protein_SHA256=seqs[key],architecture=arch[key],candidate_loci=len(g),
            assemblies=len({r['Genome_ID'] for r in g}),CDS_sha256_count=len(hashes),verified_translation_CDS_count=len(verified),
            translation_review_loci=sum(r['translation_matches_FAA']=='0' for r in g),
            multiple_verified_CDS_same_AA=int(len(verified)>1)))
check(len(markers)==28,'Global outputs require all 28 verified markers')
check(len(locus_keys)==25250 and associations==26251 and catalog_associations==30664,
      f'Global historical denominator mismatch: {len(locus_keys)} unique, {associations} Marker-GC, {catalog_associations} GC')
for name,rows in [('MARKER_SUMMARY',markers),('ANNOTATION_DISCORDANCE',disc),('SEQUENCE_DIVERSITY',seq_summary),
        ('DOMAIN_DIVERSITY',domains),('COPY_NUMBER_SUMMARY',copy),('LPLANTARUM_SUMMARY',plant),('TAXON_SUMMARY',tax),
        ('CDS_AA_DIVERSITY',cds_out),('NONDETECTIONS',neg),('PRIORITY_CASES',priorities)]:
    write(ROOT/f'ALL28_{name}.tsv',rows,list(rows[0]))
times=list(runtime_rows())
for marker in MARKERS:
    if marker=='UM021':
        times.append(dict(marker_id=marker,stage='ALL',mode='inherited_verified_checkpoint',
            wall_seconds='',max_RSS_KiB='',exit_code=0,completed_output_bytes=next(x['package_bytes'] for x in markers if x['marker_id']==marker),timing_log=''))
        continue
    measured=[x for x in times if x['marker_id']==marker and x['mode']=='executed' and x['exit_code']=='0']
    check({x['stage'] for x in measured}==set(STAGES),f'{marker}: incomplete runtime measurements')
    times.append(dict(marker_id=marker,stage='ALL',mode='executed',
        wall_seconds=round(sum(float(x['wall_seconds']) for x in measured),3),
        max_RSS_KiB=max(int(x['max_RSS_KiB']) for x in measured),exit_code=0,
        completed_output_bytes=next(x['package_bytes'] for x in markers if x['marker_id']==marker),
        timing_log=''))
write(ROOT/'PRODUCTION_RUNTIME.tsv',times,list(times[0]))
total_aa=len(sequence_hashes)
shared=Counter(tuple(sorted(v)) for v in markers_by_locus.values() if len(v)>1)
shared_description=', '.join(f"{'+'.join(g)} ({n})" for g,n in sorted(shared.items())) or 'nema'
noco=sum(x['negative'] for x in markers)
flags=sum(x['priority_rows'] for x in markers)
worst=max(int(x['max_RSS_KiB']) for x in times if x['max_RSS_KiB'])
wall=sum(float(x['wall_seconds']) for x in times if x['stage']=='ALL' and x['wall_seconds'])
bytes_=sum(x['package_bytes'] for x in markers)
issues=sum(x['translation_review'] for x in markers)
checkpoints=len(markers)*4
status_rows='\n'.join(f"| {x['marker_id']} | {x['gene_symbol']} | {x['positive']} | {x['candidate_loci']} | {x['unique_sequences']} | PASS |" for x in markers)
(ROOT/'GLOBAL_QC_REPORT.md').write_text(f'''# LAB FM · Produkcioni QC

**PASS.** Završeni su P01–P04 za 28 markera. Verifikovano je {checkpoints} modularnih kontrolnih tačaka. Svaki marker ima 507 sklapanja, uključujući 411 *Lactiplantibacillus plantarum*. AdhE koristi kopiju verifikovanog checkpointa. Pox i alsD prošli su probnu validaciju pre pokretanja drugih 25 markera.

| Jedinica | Broj |
|---|---:|
| Jedinstveni kompozitni ključevi Genome_ID–locus_tag | {len(locus_keys)} |
| Marker–lokus asocijacije | {associations} |
| Jedinstveni lokusi sa više markera | {sum(shared.values())} |
| GC–lokus asocijacije | {catalog_associations} |
| Jedinstveni AA otisci preko svih markera | {total_aa} |
| Marker–AA asocijacije | {sum(x['unique_sequences'] for x in markers)} |
| Jedinstveni FFN otisci | {len(distinct_cds)} |
| Nedetekcije po markeru i sklapanju | {noco} |
| Redovi prioriteta | {flags} |
| Marker–lokus prevodi označeni za pregled | {issues} |

Tri lokusna zbira reprodukuju retrospektivni audit. Preklopljena marker članstva su {shared_description}. Za alsD je LABG_0506 zadržan kao izvorna nedetekcija, dok zasebna FEMS korekcija menja izvorni globalni zbir 488 u revidirani 489. Četiri ciljane istorijske pox nedetekcije ostaju 0 u izvornoj matrici. Pozivi, grupe i zastavice služe poređenju i kasnijoj validaciji. Nedetekcija opisuje ishod izvornog kriterijuma. Ortologija, paralogija i aktivnost ostaju otvoreni.

## Status markera

| UM | Simbol | Izvorno pozitivna sklapanja | Kandidatski lokusi | Jedinstvene sekvence | QC |
|---|---|---:|---:|---:|---|
{status_rows}

## Resursi i sledljivost

Obrađivan je po jedan marker, uz četiri niti BLASTP i HMMER. Svako novo pokretanje ima GNU time zapis. Zbir uspešnih novih modularnih izvršavanja je {wall/60:.2f} min. Najveći pojedinačni RSS za vreme izvođenja je {worst/1024:.2f} MiB. Veličina marker paketa je {bytes_/1048576:.2f} MiB. Merena vremena izuzimaju nasleđeni AdhE i pripremu kopije ulaza. Produkcioni P01 i P04 koristili su bajt po bajt identične kopije izvornih TSV, FAA i FFN, sa 1.521 kontrolnom sumom u popisu. Izvorni paketi su ostali neizmenjeni.

Referentni panel je bio konfigurisan za AdhE. Za ostale markere P02 daje all-versus-all BLASTP i Pfam GA dokaze. P05–P07, AlphaFold, TBLASTN i nova filogenija nisu pokretani.
''')
print(f'GATE4 ready {len(markers)} markers, {associations} associations, {len(locus_keys)} loci, {total_aa} AA, {noco} nondetections, {wall:.2f}s',flush=True)

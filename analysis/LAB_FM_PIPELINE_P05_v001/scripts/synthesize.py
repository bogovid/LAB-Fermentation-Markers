from collections import Counter,defaultdict
from common import *

packages={p.name:verify_package(p) for p in (BASE,PROD,ADHE)}
tables={p.stem.removeprefix('ALL28_'):list(tsv(p)) for p in PROD.glob('ALL28_*.tsv')}
require(set(tables)==set('ANNOTATION_DISCORDANCE CDS_AA_DIVERSITY COPY_NUMBER_SUMMARY DOMAIN_DIVERSITY LPLANTARUM_SUMMARY MARKER_SUMMARY NONDETECTIONS PRIORITY_CASES SEQUENCE_DIVERSITY TAXON_SUMMARY'.split()),'Incomplete ALL28 input')
for m in CONFIG:
    for stage in ('P01','P02','P03','P04'): state(PROD/'results'/m/stage)
links=defaultdict(list)
sets=defaultdict(set)
for m in CONFIG:
    for x in tsv(PROD/'results'/m/'P01/loci.tsv'):
        links[m].append(x)
        sets[x['Locus_ID']].add(m)
overlap=[dict(Locus_ID=k,marker_ids=';'.join(sorted(v))) for k,v in sorted(sets.items()) if len(v)>1]
require(len(overlap)==1001 and all(x['marker_ids']=='UM021;UM022' for x in overlap),'adhE/adh overlap mismatch')
dump('config/shared_loci.tsv',overlap)
raw=defaultdict(list)
for x in tables['PRIORITY_CASES']:
    primary={'genome':'Genome_ID','locus':'Locus_ID','sequence':'Protein_ID'}[x['level']]
    require(bool(x[primary]),'missing case key')
    raw[x['marker_id'],x['level'],x[primary]].append(x)
lp='Lactiplantibacillus plantarum'
lpg={x['Genome_ID'] for x in tsv(BASE/'config/cohort.tsv') if x['Species_current']==lp}
proteins=defaultdict(list)
for m,rows in links.items():
    for x in rows: proteins[m,x['Protein_ID']].append(x)
dedup=[]
for (m,unit,key),rs in sorted(raw.items()):
    ids={r['Genome_ID'] for r in rs if r['Genome_ID']}
    if unit=='sequence':
        ids={r['Genome_ID'] for r in proteins[m,key]}
    flags=sorted({r['flag'] for r in rs})
    dedup.append(dict(marker_id=m,gene_symbol=rs[0]['gene_symbol'],case_level=unit,case_key=key,flag_rows=len(rs),
        distinct_flags=len(flags),flags=';'.join(flags),genomes=';'.join(sorted(ids)),
        L_plantarum_genomes=len(ids&lpg),other_genomes=len(ids-lpg),
        protein_ids=';'.join(sorted({r['Protein_ID'] for r in rs if r['Protein_ID']})),
        follow_up=';'.join(sorted({r['follow_up'] for r in rs}))))
dump('ALL28_DEDUPLICATED_PRIORITIES.tsv',dedup)
stats={(r['marker_id'],r['scope']):r for r in tables['TAXON_SUMMARY'] if r['rank']=='cohort'}
diag={(r['marker_id'],r['scope']):r for r in tables['ANNOTATION_DISCORDANCE']}
typed=defaultdict(list)
for x in dedup: typed[x['marker_id']].append(x)
run=[]
for m in CONFIG:
    for scope in ('all','L_plantarum','other'):
        sel=links[m] if scope=='all' else [x for x in links[m] if (x['Genome_ID'] in lpg)==(scope=='L_plantarum')]
        gids={r['Genome_ID'] for r in sel}
        tax=stats[m,scope]
        denom=int(tax['genomes_total'])
        cp=[x for x in tables['COPY_NUMBER_SUMMARY'] if x['marker_id']==m and x['rank']=='cohort' and x['scope']==scope]
        arch=[x for x in tables['DOMAIN_DIVERSITY'] if x['marker_id']==m and x['rank']=='cohort' and x['scope']==scope]
        require(sum(int(x['genomes']) for x in cp)==denom and sum(int(x['loci']) for x in arch)==len(sel),'Cohort summary mismatch')
        case=[x for x in typed[m] if scope=='all' or int(x['L_plantarum_genomes' if scope=='L_plantarum' else 'other_genomes'])]
        pids={x['Protein_ID'] for x in sel}
        cds_paths=PROD/'results'/m/'P04/CDS_locus_map.tsv'
        cds=defaultdict(set)
        for x in tsv(cds_paths):
            if x['Genome_ID'] in gids and x['translation_matches_FAA']=='1': cds[x['Protein_ID']].add(x['CDS_SHA256'])
        run.append(dict(marker_id=m,gene_symbol=CONFIG[m]['definition']['Gene_symbol'],scope=scope,assemblies=denom,
            positive=int(tax['positive']),nondetections=int(tax['negative']),loci=len(sel),unique_AA=len(pids),
            architectures=int(tax['observed_domain_architectures']),AA_without_GA=int(tax['sequences_without_GA_hit']),
            disjoint_positive=int(diag[m,scope]['discordant_disjoint_nonempty']),
            different_call_sets=int(diag[m,scope]['different_locus_sets']),
            multicopy_assemblies=sum(int(x['genomes']) for x in cp if int(x['candidate_copy_number'])>1),
            max_candidate_copies=max(int(x['candidate_copy_number']) for x in cp),
            multiple_CDS_same_AA=sum(len(v)>1 for v in cds.values()),
            dedup_genome_cases=sum(x['case_level']=='genome' for x in case),
            dedup_locus_cases=sum(x['case_level']=='locus' for x in case),
            dedup_sequence_cases=sum(x['case_level']=='sequence' for x in case),
            global_flag_rows=sum(x['flag_rows'] for x in case) if scope=='all' else ''))
dump('ALL28_EVIDENCE_SYNTHESIS.tsv',run)
metrics='unique_AA architectures disjoint_positive different_call_sets multicopy_assemblies max_candidate_copies nondetections'.split()
rank=[]
for scope in ('all','L_plantarum','other'):
    ss=[r for r in run if r['scope']==scope]
    for metric in metrics:
        for r in sorted(ss,key=lambda r:(-r[metric],r['marker_id'])):
            rank.append(dict(scope=scope,metric=metric,rank=1+sum(x[metric]>r[metric] for x in ss),
                marker_id=r['marker_id'],gene_symbol=r['gene_symbol'],value=r[metric],assemblies=r['assemblies']))
dump('ALL28_MARKER_RANKINGS.tsv',rank)
# Explicit translational case study selection, distinct from the exhaustive register.
prior=['UM021','UM026','UM027','UM028','UM008','UM022','UM020','UM025','UM005']
plans=['fusion_overlap_and_nondetections','pyruvate_electron_acceptor_specificity','oxygen_vs_peroxide_product','peroxidase_vs_oxidase',
       'dependent_vs_independent_mutases','zinc_MDR_Fe_SDR_and_adhE_overlap','acetate_vs_other_acyl_kinases','historical_rescue_LABG_0506','complete_architecture_vs_short_fragment']
examples={
 'UM021':'LABG_0064;LABG_0111;LABG_0262 (prior L. plantarum fusion nondetections), LABG_0505 (two loci)',
 'UM026':'LABG_0489;LABG_0493;LABG_0500;LABG_0504 (earlier divergent evidence)',
 'UM027':'Shared oxidoreductase-domain signatures; paired Npr contrast',
 'UM028':'Shared oxidoreductase-domain signatures; qualified Npr sequence pending',
 'UM008':'PF00300 and phosphohexomutase-like signatures; iPGM comparison',
 'UM022':'UM021;UM022 shared locus set in config/shared_loci.tsv',
 'UM020':'PF00871 and differential kinase profiles; substrate-control gap',
 'UM025':'LABG_0506|LABG0506_00419 (historic sequence-supported revision)',
 'UM005':'PF00121 within candidate length distribution; avoid resolving fragments by family label alone',
}
dump('CASE_STUDY_PRIORITIES.tsv',[r|{'case_order':i,'follow_up_focus':plans[i-1],
    'case_evidence_selector':examples[m]} for i,m in enumerate(prior,1) for r in run if r['scope']=='all' and r['marker_id']==m])
counts=Counter(x['case_level'] for x in dedup)
print(json.dumps({'manifests':packages,'checkpoints':112,'input_rows':{k:len(v) for k,v in tables.items()},
    'priority_flag_rows':sum(x['flag_rows'] for x in dedup),'cases_by_type':dict(counts),
    'cases_multi_flag':sum(x['distinct_flags']>1 for x in dedup),'shared_loci':len(overlap)},indent=2))

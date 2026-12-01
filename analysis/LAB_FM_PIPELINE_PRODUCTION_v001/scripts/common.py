import json, sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT.parent/'LAB_FM_PIPELINE_v001'
sys.path.insert(0,str(BASE/'scripts'))
from io_tools import tsv, write, fasta_index, sha, fail_if
from pipeline import state

AUDIT=ROOT.parent/'LAB_FERMENTATION_MARKERS_AUDIT_v001'
CONFIG=json.loads((BASE/'MARKER_CONFIG.json').read_text())
MARKERS=CONFIG['markers']
STAGES=('P01','P02','P03','P04')
HISTORY={r['Marker_ID']:r for r in tsv(AUDIT/'MARKER_ANALYSIS_STATUS.tsv')}

def check(condition,message):
    fail_if(not condition,message)

def stage_dir(marker,stage):
    return ROOT/'results'/marker/stage

def runtime_rows():
    columns=['marker_id','stage','mode','wall_seconds','max_RSS_KiB','exit_code']
    for path in sorted((ROOT/'logs/timing').glob('*/*.tsv')):
        for line in path.read_text().splitlines():
            fields=line.split('\t')
            if len(fields)!=6: continue
            row=dict(zip(columns,fields))
            size=sum(p.stat().st_size for p in stage_dir(row['marker_id'],row['stage']).rglob('*') if p.is_file())
            yield row|dict(completed_output_bytes=size,timing_log=str(path.relative_to(ROOT)))

def marker_qc(marker, pilot=False):
    p1,p2,p3,p4=(stage_dir(marker,s) for s in STAGES)
    statuses=[state(p) for p in (p1,p2,p3,p4)]
    m1,m2,m3,m4=[d['metrics'] for d in statuses]
    hist=HISTORY[marker]
    calls=list(tsv(p1/'genome_calls.tsv'))
    loci=list(tsv(p1/'loci.tsv'))
    sequences=fasta_index(p1/'unique_proteins.faa')
    protein_map={r['Locus_ID']:r for r in tsv(p1/'sequence_locus_map.tsv')}
    cds={r['Locus_ID']:r for r in tsv(p4/'CDS_locus_map.tsv')}
    arch={r['Protein_ID']:r for r in tsv(p2/'architectures.tsv')}
    taxa={(r['rank'],r['scope']):r for r in tsv(p3/'cohort_taxon_statistics.tsv')}
    check(len(calls)==len({r['Genome_ID'] for r in calls})==507,f'{marker}: cohort mismatch')
    check(sum(int(r['original_call']) for r in calls)==int(hist['Original_present_507']),f'{marker}: audit presence mismatch')
    check(len(loci)==int(hist['Original_distinct_loci']),f'{marker}: audit loci mismatch')
    check(len(loci)==len(protein_map)==len(cds),f'{marker}: CDS or protein map count mismatch')
    check(len(sequences)==len(arch)==m1['unique_sequences']==m2['input_sequences'],f'{marker}: unique sequence count mismatch')
    check(set(sequences)==set(arch)=={r['Protein_ID'] for r in loci},f'{marker}: architecture or map mismatch')
    check(all(protein_map[r['Locus_ID']]['Protein_ID']==r['Protein_ID']==cds[r['Locus_ID']]['Protein_ID'] for r in loci),f'{marker}: map identifier mismatch')
    check(int(taxa['cohort','L_plantarum']['genomes_total'])==411 and int(taxa['cohort','other']['genomes_total'])==96,f'{marker}: taxon denominator mismatch')
    check(sum(int(r['genomes_total']) for (rank,name),r in taxa.items() if rank=='species')==507,f'{marker}: species total mismatch')
    check(sum(int(r['genomes_total']) for (rank,name),r in taxa.items() if rank=='genus')==507,f'{marker}: genus total mismatch')
    ga=sum(r['has_GA_hit']=='1' for r in arch.values())
    check(m2['no_GA_hit']==len(arch)-ga,f'{marker}: GA summary mismatch')
    check(m2['Pfam_release']=='38.2',f'{marker}: Pfam release mismatch')
    check(m4['cds_loci']==len(loci) and m4['translation_review']==sum(r['translation_matches_FAA']=='0' for r in cds.values()),f'{marker}: CDS QC count mismatch')
    if pilot:
        check(m2['all_vs_all_missing_self']==0,f'{marker}: BLAST missing self HSP')
        check(m2['Pfam_mode']=='fresh_hmmscan' and ga>0,f'{marker}: No completed fresh Pfam evidence')
        check(m4['translation_review']==0,f'{marker}: Unresolved CDS–FAA translation mismatch')
    case={r['Genome_ID']:r for r in calls}
    if marker=='UM025':
        check(case['LABG_0506']['original_call']=='0' and int(hist['Revision_present_507'])==m1['positive']+1,
              'alsD prior FEMS correction not reconciled with the original layer')
    if marker=='UM026':
        check(all(case[k]['original_call']=='0' for k in ('LABG_0489','LABG_0493','LABG_0500','LABG_0504')),
              'pox historical targeted nondetections mismatch')
    return dict(marker_id=marker,gene_symbol=MARKERS[marker]['definition']['Gene_symbol'],QC='PASS',
                genomes=507,positive=m1['positive'],historical_revision_positive=int(hist['Revision_present_507']),
                candidate_loci=len(loci),unique_sequences=len(sequences),L_plantarum_positive=int(taxa['cohort','L_plantarum']['positive']),
                L_plantarum_loci=int(taxa['cohort','L_plantarum']['candidate_loci']),
                L_plantarum_unique=int(taxa['cohort','L_plantarum']['unique_sequences']),
                all_vs_all_HSP=m2['all_vs_all']['HSPs'],GA_hits=m2['GA_hits'],sequences_with_GA=ga,
                architectures=int(taxa['cohort','all']['observed_domain_architectures']),translation_review=m4['translation_review'],
                priority_rows=m4['flags'],different_CDS_same_AA=m4['identical_proteins_different_CDS'],
                package_bytes=sum(p.stat().st_size for p in (ROOT/'results'/marker).rglob('*') if p.is_file()))

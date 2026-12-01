"""Gate comparison against frozen, previously verified AdhE outcomes."""
import argparse
from collections import Counter,defaultdict
import json
from pathlib import Path
from io_tools import tsv,write,verify_package,fail_if,digest,fasta_index,sha
from pipeline import state

root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser()
p.add_argument('--results',type=Path,default=root/'results')
p.add_argument('--through',choices=('P01','P04'),default='P01')
args=p.parse_args()
marker=args.results/'UM021'
home=root.parent
previous=home/'LAB_FM_M01_ADHE_SEQUENCE_INVENTORY_v001'
family=home/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'
old_screen=home/'LAB_FM_M01_ADHE_SEQUENCE_CLASSIFICATION_v001'
for pkg in (previous,family,old_screen): verify_package(pkg)

inventory=marker/'P01'
status=state(inventory)
calls=list(tsv(inventory/'genome_calls.tsv'))
loci=list(tsv(inventory/'loci.tsv'))
seq=fasta_index(inventory/'unique_proteins.faa')
counts=Counter(r['detection'] for r in loci)
observed=dict(genomes=len(calls),positive=sum(x['original_call']=='1' for x in calls),
    disjoint=sum(x['disjoint_nonempty']=='1' for x in calls),loci=len(loci),gene_only=counts['gene_only'],
    EC_only=counts['EC_only'],gene_plus_EC=counts['gene_plus_EC'],unique_sequences=len(seq),
    L_plantarum_unique_sequences=len({r['Protein_ID'] for r in loci if r['Species_current']=='Lactiplantibacillus plantarum'}))
expected=dict(genomes=507,positive=506,disjoint=491,loci=1977,gene_only=975,EC_only=1002,gene_plus_EC=0,unique_sequences=393,L_plantarum_unique_sequences=201)
mapping={'gene_only':'gene_only','EC_only':'EC_only','gene_and_EC':'gene_plus_EC'}
oldmap={(r['Locus_ID'],r['Protein_SHA256'],mapping[r['Detection_criterion']])
        for r in tsv(previous/'ADHE_SEQUENCE_LOCUS_MAP.tsv')}
newmap={(r['Locus_ID'],r['Protein_SHA256'],r['detection']) for r in loci}
prev_calls={r['Genome_ID']:(r['Original_call_reconstructed'],r['Disjoint_nonempty_rule_sets'])
            for r in tsv(previous/'ADHE_GENOME_CALLS.tsv')}
new_calls={r['Genome_ID']:(r['original_call'],r['disjoint_nonempty']) for r in calls}
observed['locus_map_differences']=len(oldmap^newmap)
expected['locus_map_differences']=0
observed['genome_call_differences']=sum(prev_calls.get(k)!=new_calls.get(k) for k in prev_calls.keys()|new_calls.keys())
expected['genome_call_differences']=0
observed['sequence_set_differences']=len({digest(s) for s in seq.values()}^{digest(s) for s in fasta_index(previous/'ADHE_UNIQUE_PROTEINS.faa').values()})
expected['sequence_set_differences']=0
checks=[]
if args.through=='P04':
    s02,s03,s04=(state(marker/s) for s in ('P02','P03','P04'))
    observed.update(pfam_GA_hits=s02['metrics']['GA_hits'],all_vs_all_HSP=s02['metrics']['all_vs_all']['HSPs'],
                    reference_HSP=s02['metrics']['reference_blast']['HSPs'],CDS_mapped=s04['metrics']['cds_loci'])
    expected.update(pfam_GA_hits=946,all_vs_all_HSP=70980,reference_HSP=2021,CDS_mapped=1977)
    pp=next(r for r in tsv(marker/'P03/cohort_taxon_statistics.tsv') if r['rank']=='cohort' and r['scope']=='L_plantarum')
    observed['L_plantarum_genomes']=int(pp['genomes_total'])
    expected['L_plantarum_genomes']=411
    genes={'LABG_0505|LABG0505_00288','LABG_0505|LABG0505_01541'}
    reg=[r for r in tsv(marker/'P04/CDS_locus_map.tsv') if r['Locus_ID'] in genes]
    frozen={r['locus_tag']:r for r in tsv(family/'ADHE_MULTICOPY_CANDIDATES.tsv')}
    observed['W_cibaria_matching_CDS_and_protein_hashes']=sum(r['CDS_SHA256']==frozen[r['Locus_ID'].split('|')[1]]['CDS_SHA256']
                    and r['Protein_ID'].split('_',1)[1]==frozen[r['Locus_ID'].split('|')[1]]['Protein_SHA256']
                    and r['translation_matches_FAA']=='1' for r in reg)
    expected['W_cibaria_matching_CDS_and_protein_hashes']=2
    def aa_id(value):
        return value.split('_',1)[1]
    strict_fields='identity_pct alignment_length query_length subject_length qstart qend sstart send evalue bitscore'.split()
    def blast_signatures(path, both_candidate):
        return Counter((aa_id(r['query']),aa_id(r['subject']) if both_candidate else r['subject'],
            *(float(r[k]) for k in strict_fields)) for r in tsv(path))
    for label,new,old,paired in [
        ('all_vs_all',marker/'P02/all_vs_all.tsv',old_screen/'ADHE_ALL_VS_ALL_BLASTP.tsv',True),
        ('reference',marker/'P02/reference_blast.tsv',family/'ADHE_EXPANDED_BLASTP.tsv',False)]:
        first,second=blast_signatures(new,paired),blast_signatures(old,paired)
        observed[label+'_HSP_content_differences']=sum((first-second).values())+sum((second-first).values())
        expected[label+'_HSP_content_differences']=0
    profile_fields='accession model_length protein_length hmm_start hmm_end ali_start ali_end env_start env_end'.split()
    def domain_signatures(path, source):
        return Counter((aa_id(r['protein']),*(r[k] for k in profile_fields))
            for r in tsv(path) if not source or r.get('dataset')=='candidate')
    first=domain_signatures(marker/'P02/pfam_hits.tsv',False)
    second=domain_signatures(old_screen/'ADHE_PFAM_RAW.tsv',True)
    observed['Pfam_domain_content_differences']=sum((first-second).values())+sum((second-first).values())
    expected['Pfam_domain_content_differences']=0
    observed['Pfam_no_GA_hit']=s02['metrics']['no_GA_hit']
    expected['Pfam_no_GA_hit']=6
    checks=[s02['metrics'],s03['metrics'],s04['metrics']]
rows=[dict(test=k,expected=v,observed=observed[k],status='PASS' if observed[k]==v else 'FAIL') for k,v in expected.items()]
out=root/'logs'/f'regression_{args.through}.tsv'
write(out,rows,list(rows[0]))
report={'status':'PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL',
        'metrics':observed,'module_details':checks,'root':str(args.results.resolve()),
        'config_sha256':sha(root/'MARKER_CONFIG.json'),'inventory_fingerprint':status['input_fingerprint']}
(root/'logs'/f'regression_{args.through}.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
fail_if(report['status']!='PASS',f'AdhE regression mismatch; inspect {out}')

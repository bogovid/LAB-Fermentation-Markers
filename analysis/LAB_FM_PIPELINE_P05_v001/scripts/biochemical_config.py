import re
from collections import defaultdict
from common import *

rules={x['id']:x for x in tsv(ROOT/'config/curated_rules.tsv')}
leads={x['marker_id']:x for x in tsv(ROOT/'config/benchmark_targets.tsv')}
external=defaultdict(list)
for x in tsv(ROOT/'REFERENCE_EVIDENCE_REGISTER.tsv'):
    if x['literature'] and x['literature'] not in external[x['marker_id']]: external[x['marker_id']].append(x['literature'])
pstatus={x['marker_id']:x for x in tsv(ROOT/'REFERENCE_PANEL_STATUS.tsv')}
require(set(rules)==set(leads)==set(pstatus)==set(CONFIG),'Incomplete rules or benchmarks')
obs=defaultdict(list)
for x in tsv(PROD/'ALL28_DOMAIN_DIVERSITY.tsv'):
    if x['rank']=='cohort' and x['scope']=='all': obs[x['marker_id']].append(x)
biochem=[]
fam=[]
for mid,m in CONFIG.items():
    r=rules[mid]
    d=m['definition']
    gene=d['Gene_symbol']
    base={'marker_id':mid,'gene_symbol':gene,'GC_ids':d['Gene_IDs']}
    ec=d['EC_numbers']
    ecs=sorted(set(re.findall(r'\d+\.\d+\.\d+\.\d+',r['relevant_EC'])))
    ko=d['KEGG_KOs'].split(';')[0]
    refs=';'.join(f'https://enzyme.expasy.org/EC/{n}' for n in ecs)
    biochem.append(base|dict(original_EC=ec,relevant_EC_scope=r['relevant_EC'],reference_reaction=r['reaction'],
        original_KO=d['KEGG_KOs'],official_EC_links=refs,original_KO_entry=f'https://www.kegg.jp/entry/{ko}',
        evidence_level='database_and_literature_configuration__not_activity_in_cohort',
        named_primary_literature=';'.join(external[mid])))
    pfams=sorted(set(re.findall(r'PF\d{5}',r['expected_profiles'])))
    exact=' | '.join(f"{x['architecture']} [{x['unique_sequences']}]" for x in
                   sorted(obs[mid],key=lambda x:(-int(x['unique_sequences']),x['architecture']))[:4])
    fam.append(base|dict(families=r['families'],expected_profiles=r['expected_profiles'],
        possible_alternative_architectures=r['alternative_architecture'],cohort_top_observed_signatures=exact,
        differential_families=r['differential_controls'],positive_control_lead=leads[mid]['positive_assay_or_structural_lead'],
        differential_control_lead=leads[mid]['planned_differential_assay'],
        classification_rule=r['classification_rule'],state_if_insufficient='unresolved',
        evidence_level='M01.3_preliminary_replayed' if mid=='UM021' else 'provisional_family_rule_needs_benchmark',
        Pfam_model_urls=';'.join(f'https://www.ebi.ac.uk/interpro/entry/pfam/{p}/' for p in pfams),
        associated_reference_status=pstatus[mid]['panel_status'],
        source_architecture='production Pfam-A 38.2, GA; observational counts with no activity transfer'))
dump('MARKER_BIOCHEMICAL_CONFIG.tsv',biochem)
dump('MARKER_FAMILY_CONFIG.tsv',fam)
print('28 biochemical rows, 28 family rows.')

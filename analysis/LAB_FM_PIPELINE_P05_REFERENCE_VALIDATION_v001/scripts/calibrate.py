from collections import defaultdict,Counter
import json, re
from common import *
from screen import read_dom
meta=list(tsv(ROOT/'ALL28_REFERENCE_METADATA.tsv'))
by_id={r['blast_id']:r for r in meta}
by_marker=defaultdict(list)
for r in meta: by_marker[r['marker_id']].append(r)
aa=fasta_index(ROOT/'ALL28_REFERENCE_SEQUENCES.faa')
unique=fasta_index(ROOT/'inputs/unique_reference_sequences.faa')
hlog=(ROOT/'logs/reference.hmmscan.txt').read_text()
require({l.split()[1] for l in hlog.splitlines() if l.startswith('Query:')}==set(unique)
        and hlog.rstrip().endswith('[ok]'),'incomplete Pfam scan')
profiles=defaultdict(list)
for d in read_dom(ROOT/'logs/reference.domtbl'):
    key=d['protein']
    require(1<=int(d['ali_start'])<=int(d['ali_end'])<=len(unique[key]),'bad Pfam coordinate')
    profiles[key].append(d)
for x in profiles.values(): x.sort(key=lambda d:(int(d['ali_start']),int(d['ali_end']),d['accession']))
dump('ALL28_REFERENCE_PFAM.tsv',(dict(marker_id=r['marker_id'],reference_id=r['reference_id'],**d)
        for r in meta for d in profiles[r['sequence_sha256']]))
cfg={r['marker_id']:r for r in tsv(ROOT/'config/allowed_architectures.tsv')}
pf={r['marker_id']:r for r in tsv(ROOT/'config/input_family.tsv')}
bio={r['marker_id']:r for r in tsv(ROOT/'config/input_biochemical.tsv')}
require(set(by_marker)==set(pf)==set(cfg)==set(bio),'Incomplete calibration inputs')
def fam_match(q):
    r=by_id[q]
    a=[x['accession'].split('.')[0] for x in profiles[r['sequence_sha256']]]
    def subseq(w):
        it=iter(a)
        return all(any(x==d for x in it) for d in w.split(';'))
    return any(subseq(w) for w in cfg[r['marker_id']]['ordered_core_options'].split('|'))
def label(x):
    return 'positive' if x['evidence_class'].endswith('_positive') else 'differential' if x['evidence_class'].endswith('_differential') else 'insufficient'
hits=defaultdict(list)
for h in tsv(ROOT/'ALL28_REFERENCE_BLASTP.tsv'):
    require(h['query'] in aa and h['subject'] in aa,'unknown BLAST ID')
    hits[h['marker_id']].append(h)
criteria=[]
family=[]
evaluations=[]
limits=[]
status=[]
readiness=[]
benchable=[]
notes={
    'UM001':'Discriminate bound sugar; qualify independent Glk and fructokinase activity.',
    'UM002':'Qualify alternative PGI folds and PMI/dual-substrate controls.',
    'UM003':'Calibrate ATP/PPi and PfkA/PfkB as separate questions; add PPi-specific control.',
    'UM004':'Calibrate both class I and class II independently; qualify tagatose control.',
    'UM005':'Add independently assayed TPI and realistic short/alternate TIM controls.',
    'UM006':'Validate NAD and product/phosphorylation controls independently.',
    'UM007':'Qualify independent PGK and ATP-dependent contrasts with consistent coverage.',
    'UM008':'Keep iPGM as an alternate EC, qualify phosphohexomutase and shared-fold phosphatase.',
    'UM009':'Qualify other enolase-superfamily substrate controls and clipped regions.',
    'UM010':'Qualify short/long regulatory variants and PEP synthase controls.',
    'UM011':'Add exact stereo-specific positive and closely homologous MDH assay controls.',
    'UM012':'Qualify independent D-LDH and alternative substrate D2HAD controls.',
    'UM013':'Add X5P/F6P assay replicates and ThDP transketolase control.',
    'UM014':'Separate NADP and dual-cofactor forms; qualify independent Gnd.',
    'UM015':'Verify alternate lactonase and hydrolytic family specificity.',
    'UM016':'Qualify NADP/decarboxylation pairing and nondecarboxylating rival.',
    'UM017':'Add other pentose epimerase/isomerase wet-lab controls.',
    'UM018':'Calibrate independent RpiA and RpiB groups by separate fold and substrate.',
    'UM019':'Qualify short/long Pta and substrate-close phosphate propionyltransferase.',
    'UM020':'Add verified propionate/butyrate kinase reaction controls and independent bacterial AckA.',
    'UM021':'Fusion family screen only; unresolved is retained for substrate, reaction and fragment ambiguity.',
    'UM022':'Qualify zinc/iron/SDR subfamilies separately; broad EC leaves substrate and cofactor uncertainty.',
    'UM023':'Add independently assayed alternative glycyl-radical family; activator is not PFL.',
    'UM024':'Same EC in catabolic and biosynthetic contexts; add independent substrate- and role-matched anchors.',
    'UM025':'Add independent substrate-specific differential decarboxylases; reconcile experimental construct vs precursor.',
    'UM026':'Qualify phosphate/O2 exact enzyme activity and multiple quinone/ALS contrasts before reaction calls.',
    'UM027':'Add exact experimental water-forming positive and peroxide-forming comparator; shared domains lack product specificity.',
    'UM028':'Add independent exact assayed Npr from another cluster and qualified oxygen-dependent contrasts.',
}
for m,records in sorted(by_marker.items()):
    data=cfg[m]
    parent={r['blast_id']:r['blast_id'] for r in records}
    def root(k):
        while parent[k]!=k:
            parent[k]=parent[parent[k]]
            k=parent[k]
        return k
    def union(a,b):
        a,b=sorted((root(a),root(b)))
        parent[b]=a
    hash_groups=defaultdict(list)
    for r in records: hash_groups[r['sequence_sha256']].append(r['blast_id'])
    for keys in hash_groups.values():
        for b in keys[1:]: union(keys[0],b)
    for h in hits[m]:
        if float(h['identity_pct'])>=90 and min(float(h['q_HSP_coverage']),float(h['s_HSP_coverage']))>=.8:
            union(h['query'],h['subject'])
    conflicts=[ids for ids in hash_groups.values() if len({label(by_id[k]) for k in ids}-{'insufficient'})>1]
    qhits=defaultdict(list)
    for h in hits[m]:
        if h['query']==h['subject']:continue
        if (float(h['evalue'])<=float(data['evalue']) and float(h['identity_pct'])>=float(data['identity_pct'])
         and float(h['q_HSP_coverage'])>=float(data['min_q_coverage']) and float(h['s_HSP_coverage'])>=float(data['min_s_coverage'])):
            qhits[h['query']].append(h)
    # Fixed thresholds, experimental records only. Connected components remain held out intact.
    anchors=[r for r in records if r['evidence_class'].startswith('experimental_') and label(r) in ('positive','differential')
             and r['exact_cohort_match']=='0' and r['role']!='differential_context'
             and not (m=='UM025' and r['reference_id'].startswith('P23616'))]
    groups={k:{root(r['blast_id']) for r in anchors if label(r)==k} for k in ('positive','differential')}
    capable=all(len(v)>=2 for v in groups.values()) and not conflicts
    errors=0
    unresolved=0
    right=0
    if capable:
        benchable.append(m)
        for k in sorted(set.union(*groups.values())):
            hld=[r for r in anchors if root(r['blast_id'])==k]
            for r in hld:
                q=r['blast_id']
                eligible={a['blast_id'] for a in anchors if root(a['blast_id'])!=k}
                preds=defaultdict(list)
                for h in qhits[q]:
                    if h['subject'] in eligible: preds[label(by_id[h['subject']])].append(float(h['bitscore']))
                p=max(preds['positive'],default=0)
                d=max(preds['differential'],default=0)
                margin=float(data['min_margin_bits'])
                call='unresolved'
                if fam_match(q) and p and p-d>=margin: call='positive'
                elif d and d-p>=margin: call='differential'
                elif not fam_match(q) and not p: call='architecture_excludes_target'
                expected=label(r)
                hit=call==expected or (expected=='differential' and call=='architecture_excludes_target')
                right+=int(hit)
                unresolved+=int(call=='unresolved')
                errors+=int(not hit and call!='unresolved')
                evaluations.append(dict(marker_id=m,benchmark='fixed_threshold_leave_cluster_out',holdout_reference=q,
                    holdout_group=k,eligible_training_controls=len(eligible),expected=expected,call=call,
                    compatible_GA_architecture=int(fam_match(q)),best_positive_bits=p,best_differential_bits=d,
                    outcome='PASS' if hit else 'UNRESOLVED' if call=='unresolved' else 'CONFLICT'))
    else:
        evaluations.append(dict(marker_id=m,benchmark='not_run_insufficient_independent_experimental_roles',
                    holdout_reference='',holdout_group='',eligible_training_controls=len(anchors),expected='',call='unresolved',
                    compatible_GA_architecture='',best_positive_bits='',best_differential_bits='',outcome='NOT_EVALUABLE'))
    counts=Counter(r['evidence_class'] for r in records)
    pos_ok=sum(fam_match(r['blast_id']) for r in records if label(r)=='positive')
    pos_hash={r['sequence_sha256'] for r in records if label(r)=='positive'}
    diff_hash={r['sequence_sha256'] for r in records if label(r)=='differential'}
    for r in records:
        q=r['blast_id']
        features=profiles[r['sequence_sha256']]
        alternative_candidates=[h for h in hits[m] if h['query']==q and label(by_id[h['subject']]) not in (label(r),'insufficient')]
        alternate=max(alternative_candidates,key=lambda x:float(x['bitscore']),default={})
        family.append(dict(marker_id=m,reference_id=r['reference_id'],family=r['family_label'],evidence_class=r['evidence_class'],
            exact_AA_hash=r['sequence_sha256'],nonindependence_group=root(q),same_AA_members=len(hash_groups[r['sequence_sha256']]),
            ordered_domains=';'.join(f"{x['accession']}:{x['ali_start']}-{x['ali_end']}" for x in features) or 'NO_GA_HIT',
            expected_positive_architecture=int(fam_match(q)),best_cross_role_reference=alternate.get('subject',''),
            cross_role_identity=alternate.get('identity_pct',''),cross_role_bitscore=alternate.get('bitscore',''),
            cross_role_q_coverage=alternate.get('q_HSP_coverage',''),cross_role_s_coverage=alternate.get('s_HSP_coverage',''),
            flags=';'.join(filter(None,[
                'identical_sequence_opposed_roles' if hash_groups[r['sequence_sha256']] in conflicts else '',
                'positive_core_profile_mismatch' if label(r)=='positive' and not fam_match(q) else '',
                'differential_shares_target_core' if label(r)=='differential' and fam_match(q) else '',
                'same_EC_context_only' if r['role']=='differential_context' else '',
                'cohort_exact' if r['exact_cohort_match']=='1' else '']))))
    lengths=sorted(int(r['sequence_length']) for r in records if label(r)=='positive')
    criteria.append(data|dict(gene_symbol=pf[m]['gene_symbol'],original_EC=bio[m]['original_EC'],
                observed_positive_min_aa=min(lengths),observed_positive_max_aa=max(lengths),
                length_use='family-specific observed interval; outside triggers review, not a proof of truncation',
                fragment_rule='single-HSP coverage or missing expected component flags unresolved; keep raw termini',
                functional_residue_policy='2NPX active Cys site has a public M-CSA record; map before use; no rule applied' if m=='UM028' else 'require experimentally documented coordinate mapping before using residues; no rule applied',
                marker_discriminator=pf[m]['classification_rule'],threshold_status='prototype_fixed_internal_holdout' if capable else 'prototype_uncalibrated'))
    blockers=[]
    if not counts['experimental_positive']: blockers.append('no calibrated experimental positive')
    if not counts['experimental_differential']: blockers.append('no experimental differential')
    if not capable: blockers.append('fewer than two independent experimental clusters in one or both roles')
    if conflicts: blockers.append('same AA has opposed roles')
    if pos_ok<len([r for r in records if label(r)=='positive']): blockers.append('some positives lack the prototype core signature')
    if errors or unresolved: blockers.append('held-out unresolved or conflicting calls')
    limit='; '.join(blockers)
    if conflicts or not pos_ok or m=='UM027':
        ready='BLOCKED'
    elif capable and not errors and not unresolved and m=='UM021':
        ready='READY'
    else: ready='CONDITIONAL'
    status.append(dict(marker_id=m,gene_symbol=pf[m]['gene_symbol'],positive_references=sum(counts[k] for k in ('experimental_positive','computational_positive')),
        differential_references=sum(counts[k] for k in ('experimental_differential','computational_differential')),
        experimental_positive=counts['experimental_positive'],computational_positive=counts['computational_positive'],
        experimental_differential=counts['experimental_differential'],computational_differential=counts['computational_differential'],
        insufficient_evidence=counts['insufficient_evidence'],positive_distinct_AA=len(pos_hash),differential_distinct_AA=len(diff_hash),
        positive_with_expected_core=pos_ok,QC='PASS_REFERENCE_FILES',readiness=ready))
    limits.append(dict(marker_id=m,gene_symbol=pf[m]['gene_symbol'],limitations=limit,missing_or_required_evidence=notes[m]))
    readiness.append(dict(marker_id=m,gene_symbol=pf[m]['gene_symbol'],status=ready,
                independent_experimental_positive_clusters=len(groups['positive']),independent_experimental_differential_clusters=len(groups['differential']),
                heldout_pass=right,heldout_unresolved=unresolved,heldout_conflict=errors,
                rationale=(limit+'; ' if limit else '')+notes[m],release_scope='family screen only' if ready=='READY' else 'no independent production permission'))
dump('ALL28_REFERENCE_FAMILY_MAP.tsv',family)
dump('ALL28_CALIBRATION_CRITERIA.tsv',criteria)
dump('ALL28_CALIBRATION_RESULTS.tsv',evaluations)
dump('ALL28_REFERENCE_PANEL_STATUS.tsv',status)
dump('ALL28_EVIDENCE_LIMITATIONS.tsv',limits)
dump('ALL28_SEARCH_READINESS.tsv',readiness)
print(json.dumps(dict(references=len(meta),distinct_AA=len(unique),markers=len(status),holdout_markers=benchable,
      readiness=dict(Counter(r['status'] for r in readiness)),GA_rows=sum(map(len,profiles.values())),
      no_GA=len(unique)-len(profiles)),indent=2))

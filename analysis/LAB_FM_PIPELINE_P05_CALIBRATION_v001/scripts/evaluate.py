from collections import defaultdict, Counter
from common import *
from screen import read_dom
from evidence import evidence_level

rows = list(tsv(ROOT/'ALL28_FINAL_REFERENCE_METADATA.tsv'))
meta = {r['blast_id']: r for r in rows}
seqs = fasta_index(ROOT/'ALL28_FINAL_REFERENCE_SEQUENCES.faa')
unique = fasta_index(ROOT/'inputs/unique_reference_sequences.faa')
require(set(seqs)==set(meta) and len(meta)==len(rows),'reference IDs')
require(all(digest(seqs[k])==r['sequence_sha256'] and len(seqs[k])==int(r['sequence_length'])
            for k,r in meta.items()),'sequence metadata integrity')
pftext=(ROOT/'logs/reference.hmmscan.txt').read_text()
require(pftext.rstrip().endswith('[ok]') and
        {s.split()[1] for s in pftext.splitlines() if s.startswith('Query:')}==set(unique),'Pfam completeness')
domains=defaultdict(list)
raw=list(read_dom(ROOT/'logs/reference.domtbl'))
for d in raw:
    require(1<=int(d['ali_start'])<=int(d['ali_end'])<=len(unique[d['protein']]),'Pfam coordinates')
    domains[d['protein']].append(d)
for ds in domains.values():
    ds.sort(key=lambda d:(int(d['ali_start']),int(d['ali_end']),d['accession']))
dump('ALL28_REFERENCE_PFAM.tsv',raw)
by_marker=defaultdict(list)
for key,r in meta.items():
    by_marker[r['marker_id']].append(key)
hits=defaultdict(list)
self_hits=set()
for h in tsv(ROOT/'ALL28_REFERENCE_BLASTP.tsv'):
    q,s=h['query'],h['subject']
    require(meta[q]['marker_id']==meta[s]['marker_id']==h['marker_id'],'cross-panel alignment')
    hits[q].append(h)
    if q==s:
        self_hits.add(q)
require(self_hits==set(meta),'missing BLAST self hit')
cfg={r['marker_id']:r for r in tsv(ROOT/'config/allowed_architectures.tsv')}
biochem={r['marker_id']:r for r in tsv(ROOT/'config/input_biochemical.tsv')}
family_cfg={r['marker_id']:r for r in tsv(ROOT/'config/input_family.tsv')}
prior={r['marker_id']:r for r in tsv(ROOT.parent/'LAB_FM_PIPELINE_P05_REFERENCE_VALIDATION_v001'/'ALL28_EVIDENCE_LIMITATIONS.tsv')}
require(set(cfg)==set(biochem)==set(family_cfg)==set(prior)==set(by_marker) and len(cfg)==28,'marker coverage')

def polarity(r):
    return 'target' if r['evidence_class'].endswith('_positive') else (
        'differential' if r['evidence_class'].endswith('_differential') else 'unknown')

def label(k, track):
    r=meta[k]
    if track=='family' and r['marker_id']=='UM022' and r['reference_id']=='P25437':
        return 'target'
    return polarity(r)

def family_key(r):
    if r['marker_id']=='UM008' and polarity(r)=='target':
        return 'iPGM_EC_5.4.2.12' if r['enzyme_EC']=='5.4.2.12' else 'dPGM_EC_5.4.2.11'
    return r['family_label']

def architecture(k, options):
    a=[d['accession'].split('.')[0] for d in domains[meta[k]['sequence_sha256']]]
    return any(all(any(x==profile for x in it) for profile in option.split(';'))
               for option in options.split('|') for it in [iter(a)])

def thresholds(data, scenario):
    di, dc, dm={'relaxed':(-5,-.05,-5),'baseline':(0,0,0),'strict':(5,.05,5)}[scenario]
    e=float(data['evalue'])*{'relaxed':10,'baseline':1,'strict':.1}[scenario]
    return float(data['identity_pct'])+di,float(data['min_q_coverage'])+dc,float(data['min_s_coverage'])+dc,e,float(data['min_margin_bits'])+dm

def compare(q, training, track, opts, params):
    identity,qcov,scov,ev,margin=params
    scores=defaultdict(float)
    best_target=''
    for h in hits[q]:
        s=h['subject']
        if s not in training or float(h['identity_pct'])<identity or float(h['evalue'])>ev:
            continue
        if float(h['q_HSP_coverage'])<qcov or float(h['s_HSP_coverage'])<scov:
            continue
        side=label(s,track)
        score=float(h['bitscore'])
        if score>scores[side]:
            scores[side]=score
            if side=='target':
                best_target=s
    p,d=scores['target'],scores['differential']
    match=architecture(q,opts)
    call='unresolved'
    if match and p and p-d>=margin:
        call='target'
    elif d and d-p>=margin:
        call='differential'
    elif track=='family' and not match and not p:
        call='differential'
    return call,p,d,int(match),best_target

cal,sens,readiness,criteria,limits,evidence=[],[],[],[],[],[]
for marker, keys in sorted(by_marker.items()):
    data=cfg[marker]
    opts=data['ordered_core_options']
    if marker=='UM008':
        opts='PF00300|PF01676;PF06415'
    parent={k:k for k in keys}
    def root(k):
        while parent[k]!=k:
            k=parent[k]
        return k
    def union(q,s):
        a,b=sorted((root(q),root(s)))
        parent[b]=a
    exact={}
    for q in keys:
        sh=meta[q]['sequence_sha256']
        if sh in exact:
            union(q,exact[sh])
        exact[sh]=q
        for h in hits[q]:
            if float(h['identity_pct'])>=90 and min(float(h['q_HSP_coverage']),float(h['s_HSP_coverage']))>=.8:
                union(q,h['subject'])
    # The recurrent research construct and its canonical alias share provenance.
    for q in keys:
        for s in keys:
            if meta[q]['reference_id']=='PDB_4RJJ_1' and meta[s]['reference_id'].startswith('Q04789'):
                union(q,s)

    counts={}
    for track in ('family','function'):
        anchors={q for q in keys if meta[q]['evidence_class'].startswith('experimental_')
            and str(meta[q]['exact_cohort_match'])=='0' and meta[q]['role']!='differential_context'
            and not (marker=='UM025' and meta[q]['reference_id'].startswith('P23616'))
            and not meta[q]['reference_id'].startswith('PDB_5VN0')
            and (track=='family' or meta[q]['P05_2_evidence_origin']=='direct_activity')}
        roles={side:{root(q) for q in anchors if label(q,track)==side} for side in ('target','differential')}
        complete=min(map(len,roles.values()))>=2 and not roles['target'] & roles['differential']
        target_core=sum(label(k,track)=='target' and architecture(k,opts) for k in keys)
        for scenario in ('relaxed','baseline','strict'):
            params=thresholds(data,scenario)
            tally=Counter()
            if complete:
                for q in sorted(anchors):
                    train={s for s in anchors if root(s)!=root(q)}
                    call,p,d,core,best=compare(q,train,track,opts,params)
                    expected=label(q,track)
                    outcome='PASS' if call==expected else 'UNRESOLVED' if call=='unresolved' else 'CONFLICT'
                    tally[outcome]+=1
                    cal.append(dict(marker_id=marker,track=track,scenario=scenario,reference=q,
                        reference_family=family_key(meta[q]),group=root(q),expected=expected,call=call,
                        positive_bits=p,differential_bits=d,GA_core=core,best_target=best,outcome=outcome))
            elif scenario=='baseline':
                cal.append(dict(marker_id=marker,track=track,scenario=scenario,reference='',reference_family='',
                    group='',expected='',call='',positive_bits='',differential_bits='',GA_core='',best_target='',outcome='NOT_EVALUABLE'))
            all_panel_calls=Counter(compare(q,{s for s in keys if root(s)!=root(q) and label(s,track)!='unknown'},
                track,opts,params)[0] for q in keys)
            sens.append(dict(marker_id=marker,track=track,scenario=scenario,identity=params[0],q_coverage=round(params[1],3),
                s_coverage=round(params[2],3),evalue=params[3],margin_bits=params[4],
                benchmark='leave_group_out' if complete else 'insufficient_experimental_groups',
                passes=tally['PASS'],conflicts=tally['CONFLICT'],unresolved=tally['UNRESOLVED'],
                descriptive_target_calls=all_panel_calls['target'] if track=='family' else '',
                descriptive_differential_calls=all_panel_calls['differential'] if track=='family' else '',
                descriptive_unresolved=all_panel_calls['unresolved'] if track=='family' else ''))
            if scenario=='baseline':
                counts[track]=(roles,tally,complete,target_core)
        for fam in sorted({family_key(meta[q]) for q in keys if polarity(meta[q])=='target'}):
            subset=[q for q in keys if family_key(meta[q])==fam and polarity(meta[q])=='target']
            fam_opts=opts
            if marker=='UM008':
                fam_opts='PF01676;PF06415' if fam.startswith('iPGM') else 'PF00300'
            observed={len(seqs[q]) for q in subset}
            criteria.append(dict(marker_id=marker,track=track,family=fam,ordered_GA=fam_opts,
                identity_pct=data['identity_pct'],min_q_coverage=data['min_q_coverage'],min_s_coverage=data['min_s_coverage'],
                evalue=data['evalue'],min_margin_bits=data['min_margin_bits'],min_reference_length=min(observed),
                max_reference_length=max(observed),EC_scope=';'.join(sorted({meta[q]['enzyme_EC'] for q in subset})),
                discriminator=family_cfg[marker]['classification_rule'],
                diagnostics=prior[marker]['missing_or_required_evidence'],
                family_qualified_controls=len({root(q) for q in subset if q in anchors}),
                use='family bench at marker level; family-specific thresholds provisional' if track=='family' else
                'no release for reaction prediction; require exact activity and competing assays per family',
                gate='missing core/partial coverage or competing hit blocks promotion'))
    fam_roles,fam_tally,fam_complete,target_core=counts['family']
    fn_roles,fn_tally,fn_complete,_=counts['function']
    fstatus='READY' if (marker=='UM021' and fam_complete and fam_tally['PASS'] and
                        not (fam_tally['UNRESOLVED']+fam_tally['CONFLICT'])) else 'CONDITIONAL' if target_core else 'BLOCKED'
    fnstatus='BLOCKED' if marker=='UM027' else 'CONDITIONAL'
    readiness.append(dict(marker_id=marker,gene_symbol=family_cfg[marker]['gene_symbol'],
        FAMILY_DETECTION_READINESS=fstatus,SPECIFIC_FUNCTION_READINESS=fnstatus,
        family_positive_groups=len(fam_roles['target']),family_differential_groups=len(fam_roles['differential']),
        function_positive_groups=len(fn_roles['target']),function_differential_groups=len(fn_roles['differential']),
        family_pass=fam_tally['PASS'],family_unresolved=fam_tally['UNRESOLVED'],family_conflict=fam_tally['CONFLICT'],
        family_scope='ordered fusion architecture' if fstatus=='READY' else 'provisional family screen',
        specific_function_limit='H2O/H2O2 product assignment blocked' if fnstatus=='BLOCKED' else 'no externally independent reaction benchmark'))
    limits.append(dict(marker_id=marker,gene_symbol=family_cfg[marker]['gene_symbol'],
        inherited_gaps=prior[marker]['missing_or_required_evidence'],function_block='Independent direct-assay groups and a qualified reaction discriminator are required',
        underrepresented_families=';'.join(sorted({r['family'] for r in criteria if r['marker_id']==marker and r['track']=='function' and r['family_qualified_controls']<2}))))
    for q in keys:
        r=meta[q]
        core=architecture(q,opts)
        support = label(q,'family')=='target' and core
        tier = evidence_level(family_supported=support,
            partial_or_conflicting=label(q,'family')=='target' and not core)
        evidence.append(dict(marker_id=marker,reference_id=r['reference_id'],sequence_sha256=r['sequence_sha256'],
            biological_origin=r['P05_2_evidence_origin'],reference_role=polarity(r),family_role=label(q,'family'),
            family=family_key(r),group=root(q),compatible_GA=int(core),exact_cohort_match=r['exact_cohort_match'],
            reference_support_scope=tier,qualifier='Scope is support for the target; a differential can have direct evidence for its own reaction',
            ordered_domains=';'.join(d['accession'] for d in domains[r['sequence_sha256']])))

dump('ALL28_REFERENCE_EVIDENCE_LEVELS.tsv',evidence)
dump('ALL28_FAMILY_CRITERIA.tsv',(r for r in criteria if r['track']=='family'))
dump('ALL28_FUNCTION_CRITERIA.tsv',(r for r in criteria if r['track']=='function'))
dump('ALL28_CALIBRATION_RESULTS.tsv',cal)
dump('ALL28_THRESHOLD_SENSITIVITY.tsv',sens)
dump('ALL28_DUAL_READINESS.tsv',readiness)
dump('ALL28_REMAINING_LIMITATIONS.tsv',limits)
print('PASS',len(rows),'panel memberships',len(unique),'unique sequences',len(raw),'Pfam hits',len(self_hits),'BLAST self hits')
for track in ('FAMILY_DETECTION_READINESS','SPECIFIC_FUNCTION_READINESS'):
    print(track,Counter(r[track] for r in readiness))

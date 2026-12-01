from collections import Counter,defaultdict
from statistics import median
from common import *
from diversity import P,raw_fasta
import sys

def matching(pattern,record):
    it=iter(record)
    return all(any(k==x for x in it) for k in pattern.split(';'))

def refs_cfg():
    refseq=raw_fasta(CAL/'ALL28_FINAL_REFERENCE_SEQUENCES.faa')
    refmeta={r['blast_id']:r for r in rows(CAL/'ALL28_FINAL_REFERENCE_METADATA.tsv')}
    domains=defaultdict(list)
    for r in rows(CAL/'ALL28_REFERENCE_PFAM.tsv'):
        domains[r['protein']].append((int(r['ali_start']),int(r['ali_end']),r['accession'].split('.')[0]))
    rules=list(rows(ROOT/'config/families.tsv'))
    for rule in rules:
        m=rule['marker_id']
        rule['reference_ids']=[f'{m}__{k}' for k in rule['frozen_refs'].split(',')]
        for k in rule['reference_ids']:
            assert digest(refseq[k])==refmeta[k]['sequence_sha256']
            pf=[x[2] for x in sorted(domains[refmeta[k]['sequence_sha256']])]
            assert matching(rule['required_order'],pf),(rule['group'],k,pf)
    for r in rows(ROOT/'FUNCTIONAL_RESIDUE_REGISTER.tsv'):
        if r['status']=='map':
            assert int(r['position_1based'])>0 and refseq[r['frozen_ref']][int(r['position_1based'])-1]==r['residue'],r
            assert r['frozen_ref'] in next(x['reference_ids'] for x in rules if x['group']==r['group'])
    return rules,refseq,refmeta

def choose(rule,candidate):
    labels=rule['candidate_family'].split(',')
    pf=[x.split('.')[0] for x in candidate['ordered_GA'].split(';') if x]
    return (candidate['evidence']=='E3' and candidate['marker_id']==rule['marker_id'] and
        ('*' in labels or candidate['family'] in labels) and matching(rule['required_order'],pf))

def make_set(rule, data, refseq, refmeta, root, smoke=False):
    group,m=rule['group'],rule['marker_id']
    d=root/group
    d.mkdir(exist_ok=True,parents=True)
    cp=d/'_PREPARED.json'
    mf=d/'manifest.tsv'
    if complete(cp):
        return next(rows(mf))
    seqs=raw_fasta(P/'markers'/m/'candidate_sequences.faa')
    subset=[r for r in data if choose(rule,r)]
    if smoke:
        first=set(sorted({r['Protein_SHA256'] for r in subset})[:3])
        subset=[r for r in subset if r['Protein_SHA256'] in first][:8]
    biology={r['Protein_SHA256']:seqs[r['Protein_SHA256']] for r in subset}
    assert all(digest(s)==h for h,s in biology.items())
    all_seqs=biology|{digest(refseq[k]):refseq[k] for k in rule['reference_ids']}
    fixed={
       'AdhE_fusion':{'UM021__PDB_13HE_1'},
       'Nox_like':{'UM027__PDB_5VN0_1'},
    }.get(group,set())
    references=[]
    for k in rule['reference_ids']:
        meta=refmeta[k]
        references.append(dict(frozen_ref=k,tip='S'+digest(refseq[k]),accession=meta['accession'],
            role=meta['role'],evidence=meta['evidence_class'],construct_review=int(k in fixed)))
    tree_review=defaultdict(set)
    for r in subset:
        h=r['Protein_SHA256']
        if r['historical_adhE_partial']=='1':
            tree_review[h].add('historical_fragment')
    for k in fixed: tree_review[digest(refseq[k])].add('construct_review')
    clean_ref_lengths=[len(refseq[k]) for k in rule['reference_ids'] if k not in fixed]
    anchor=median(clean_ref_lengths)
    for h,s in all_seqs.items():
        if not .70*anchor <= len(s) <= 1.35*anchor: tree_review[h].add('length_review')
        if (len(s)-sum(a in 'ACDEFGHIKLMNPQRSTVWY' for a in s))/len(s)>.01: tree_review[h].add('ambiguity_review')
    complete_seqs={h:s for h,s in all_seqs.items() if not tree_review[h]}
    loci=[{k:r[k] for k in ('Genome_ID','Species_current','Genus','Protein_ID','Protein_SHA256','family')}|
        dict(tip='S'+r['Protein_SHA256'],tree_review=';'.join(sorted(tree_review[r['Protein_SHA256']]))) for r in subset]
    fa=d/'all_review.faa'
    primary=d/'primary_input.faa'
    write_fasta(fa,(('S'+h,s) for h,s in sorted(all_seqs.items())))
    write_fasta(primary,(('S'+h,s) for h,s in sorted(complete_seqs.items())))
    tsv(d/'locus_map.tsv',['Genome_ID','Species_current','Genus','Protein_ID','Protein_SHA256','family','tip','tree_review'],loci)
    tsv(d/'reference_map.tsv',list(references[0]),references)
    seqrows=[dict(tip='S'+h,aa=len(s),candidate=int(h in biology),
        tree_review=';'.join(sorted(tree_review[h]))) for h,s in sorted(all_seqs.items())]
    tsv(d/'tip_map.tsv',list(seqrows[0]),seqrows)
    result=dict(group=group,marker_id=m,marker=rule['marker'],GA_order=rule['required_order'],
        loci=len(subset),candidate_unique_AA=len(biology),refs=len(references),distinct_tips=len(all_seqs),
        primary_tips=len(complete_seqs),excluded_review_tips=len(all_seqs)-len(complete_seqs),
        state='prepared_for_alignment' if len(complete_seqs)>=4 and biology else 'small_or_reference_only',
        directory=str(d.relative_to(ROOT)),scope=rule['scope'])
    tsv(mf,list(result),[result])
    checkpoint(cp,[fa,primary,d/'locus_map.tsv',d/'reference_map.tsv',d/'tip_map.tsv',mf,ROOT/'config/families.tsv'])
    return result

def prepare(smoke=False):
    rules,rs,rm=refs_cfg()
    data=list(rows(P/'ALL28_CANDIDATE_CLASSIFICATION.tsv'))
    root=ROOT/'tests/families' if smoke else ROOT/'results/families'
    plan=[]
    covered=set()
    for rule in rules:
        if smoke and rule['group'] not in {'TPI','iPGM','Npr_like'}:
            continue
        row=make_set(rule,data,rs,rm,root,smoke)
        plan.append(row)
        covered.update((r['marker_id'],r['Protein_ID']) for r in data if choose(rule,r))
    tsv((ROOT/'tests' if smoke else ROOT)/'PHYLOGENETIC_FAMILY_MANIFEST.tsv',list(plan[0]),plan)
    if not smoke:
        marks={r['marker_id'] for r in rules}
        out=[r for r in data if r['marker_id'] in marks and r['evidence']=='E3' and (r['marker_id'],r['Protein_ID']) not in covered]
        tsv(ROOT/'EVOLUTIONARY_E3_UNASSIGNED.tsv',list(data[0]),out)
    print('PASS',len(plan),'family manifests; smoke =',smoke)

if __name__=='__main__':
    prepare('--smoke' in sys.argv)

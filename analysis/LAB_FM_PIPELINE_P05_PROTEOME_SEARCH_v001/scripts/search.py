from collections import defaultdict
from common import *
import sys

PILOTS=('UM021','UM005','UM008')
FIELDS='qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'.split()
SCENARIOS={'relaxed':(-5,-.05,10,-5),'baseline':(0,0,1,0),'strict':(5,.05,.1,5)}

def domtbl(p, scan):
    with p.open() as f:
        for line in f:
            if line.startswith('#'):
                continue
            x=line.split(maxsplit=22)
            if scan:
                model, seq, size=x[1],x[3],x[5]
            else:
                model, seq, size=x[4],x[0],x[2]
            yield seq,(model,int(x[17]),int(x[18]),float(x[13]),float(x[12])),int(size)

def order(ds):
    return sorted(set(ds),key=lambda x:(x[1],x[2],x[0],x[3],x[4]))

def matches(ds, rule):
    accessions=[d[0].split('.')[0] for d in ds]
    for option in rule.split('|'):
        it=iter(accessions)
        if all(any(x==a for x in it) for a in option.split(';')):
            return True
    return False

def dataset():
    cfg=defaultdict(list)
    refs=defaultdict(dict)
    ev={(x['marker_id'],x['reference_id']):x for x in rows(CAL/'ALL28_REFERENCE_EVIDENCE_LEVELS.tsv')}
    for r in rows(ROOT/'config/ALL28_FAMILY_CRITERIA.tsv'):
        cfg[r['marker_id']].append(r)
    for r in rows(CAL/'ALL28_FINAL_REFERENCE_METADATA.tsv'):
        r['family_role']=ev[r['marker_id'],r['reference_id']]['family_role']
        refs[r['marker_id']][r['blast_id']]=r
    return cfg,refs

def cache_pfam():
    cache={}
    provenance={}
    for m in sorted(p.name for p in (PROD/'results').glob('UM*') if p.is_dir()):
        p=PROD/'results'/m
        qc=json.loads((p/'P02/_SUCCESS.json').read_text())['metrics']
        assert qc['Pfam_release']=='38.2',m
        seqs={name.split()[0]:seq for name,seq in fasta(p/'P01/unique_proteins.faa')}
        ds={k:[] for k in seqs}
        for r in rows(p/'P02/pfam_hits.tsv'):
            ds[r['protein']].append((r['accession'],int(r['ali_start']),int(r['ali_end']),
                float(r['independent_evalue']),float(r['domain_bitscore'])))
        assert sum(not t for t in ds.values())==qc['no_GA_hit'],m
        for k,seq in seqs.items():
            h=digest(seq.rstrip('*'))
            if seq.endswith('*'):
                continue
            new=order(ds[k])
            signature=lambda v:[x[:3] for x in v]
            if h in cache and signature(cache[h])!=signature(new):
                provenance[h]='conflicting_cache_rescan'
            elif h not in cache:
                cache[h]=new
                provenance[h]=f'P02:{m}'
    return {h:ds for h,ds in cache.items() if provenance[h]!='conflicting_cache_rescan'},provenance

def blast_rows(p):
    with p.open() as f:
        for line in f:
            assert not line.startswith('#')
            vals=line.rstrip('\n').split('\t')
            yield dict(zip(FIELDS,vals,strict=True))

def query_raw(marker,d,rules,ref,dbcount):
    output=d/'discovery.tsv'
    houtput=d/'targeted.domtbl'
    done=d/'_DISCOVERY.json'
    if complete(done):
        return output,houtput
    q=CAL/'panels'/f'{marker}.faa'
    assert {h for h,s in fasta(q)}==set(ref)
    logcmd(['blastp','-query',str(q),'-db',str(ROOT/'db/cohort'),'-seg','yes','-comp_based_stats','2',
        '-evalue','0.001','-num_threads','4','-max_target_seqs',str(dbcount),'-outfmt','6 '+' '.join(FIELDS)],
        output,d/'discovery.log')
    profiles=sorted({p for rule in rules for p in rule['ordered_GA'].replace('|',';').split(';')})
    keys=d/'profiles.txt'
    accession_versions={x.split()[1].split('.')[0]:x.split()[1] for x in (ROOT/'db/pfam_accessions.txt').read_text().splitlines()}
    keys.write_text(''.join(accession_versions[k]+'\n' for k in profiles))
    hmms=d/'profiles.hmm'
    logcmd(['hmmfetch','-f',str(PFAM),str(keys)],hmms,d/'hmmfetch.log')
    got=[line.split()[1].split('.')[0] for line in hmms.read_text().splitlines() if line.startswith('ACC ')]
    assert sorted(got)==profiles,(marker,got,profiles)
    logcmd(['hmmsearch','--cpu','3','--cut_ga','--noali','--domtblout',str(houtput),str(hmms),
            str(ROOT/'db/unique.faa')],d/'targeted.stdout',d/'hmmsearch.log')
    assert (d/'targeted.stdout').read_text().rstrip().endswith('[ok]'),marker
    checkpoint(done,[output,houtput,keys,hmms,d/'targeted.stdout'])
    return output,houtput

def relaxed_segment(h):
    return float(h['evalue'])<=0.001 and float(h['bitscore'])>=40 and int(h['length'])>=35

def passing(h,rule,scenario):
    di,dc,de,dm=SCENARIOS[scenario]
    return (float(h['pident'])>=float(rule['identity_pct'])+di and
        (int(h['qend'])-int(h['qstart'])+1)/int(h['qlen'])>=float(rule['min_q_coverage'])+dc and
        (int(h['send'])-int(h['sstart'])+1)/int(h['slen'])>=float(rule['min_s_coverage'])+dc and
        float(h['evalue'])<=float(rule['evalue'])*de)

def main(marker):
    d=ROOT/'markers'/marker
    d.mkdir(exist_ok=True)
    done=d/'_SUCCESS.json'
    if complete(done):
        print(marker,'verified checkpoint')
        return
    db=json.loads((ROOT/'db/counts.json').read_text())
    cfg,refs=dataset()
    rules,ref=cfg[marker],refs[marker]
    assert len({tuple(r[k] for k in ['identity_pct','min_q_coverage','min_s_coverage','evalue','min_margin_bits']) for r in rules})==1
    raw,targeted=query_raw(marker,d,rules,ref,db['unique'])
    ds=defaultdict(list)
    for h,item,length in domtbl(targeted,False):
        assert 1<=item[1]<=item[2]<=length
        ds[h].append(item)
    hmm={h for h,v in ds.items() if any(matches(order(v),r['ordered_GA']) for r in rules)}
    sources=defaultdict(set)
    orig=set()
    for r in rows(PROD/'results'/marker/'P01/loci.tsv'):
        h=r['Protein_SHA256']
        orig.add(h)
        sources[h].add('original_audit')
    by_hash=defaultdict(list)
    for h in blast_rows(raw):
        assert h['qseqid'] in ref
        k=h['sseqid']
        if relaxed_segment(h) and ref[h['qseqid']]['family_role']=='target':
            sources[k].add('positive_BLAST_segment')
        by_hash[k].append(h)
    for h in hmm:
        sources[h].add('whole_proteome_GA_core')
    wanted=set(sources)
    seqs={h:s for h,s in fasta(ROOT/'db/unique.faa') if h in wanted}
    assert set(seqs)==wanted and all(digest(s)==h for h,s in seqs.items()),marker
    cand=d/'candidate_sequences.faa'
    write_fasta(cand,seqs.items())
    reverse=d/'candidate_vs_panel.tsv'
    panel_db=d/'reference'
    logcmd(['makeblastdb','-in',str(CAL/'panels'/f'{marker}.faa'),'-dbtype','prot','-out',str(panel_db)],None,d/'reverse_makeblastdb.log')
    logcmd(['blastp','-query',str(cand),'-db',str(panel_db),'-seg','yes','-comp_based_stats','2',
        '-evalue','0.001','-num_threads','4','-max_target_seqs','1000','-outfmt','6 '+' '.join(FIELDS)],
        reverse,d/'reverse_blast.log')
    scores=defaultdict(list)
    for hit in blast_rows(reverse):
        assert hit['qseqid'] in seqs and hit['sseqid'] in ref
        assert int(hit['qlen'])==len(seqs[hit['qseqid']]) and int(hit['slen'])==int(ref[hit['sseqid']]['sequence_length'])
        scores[hit['qseqid']].append(hit)
    cache,provenance=cache_pfam()
    cache.update({h:v for h,v in load_fresh_cache(marker).items() if h not in cache})
    missing=wanted-cache.keys()
    new=d/'novel_to_Pfam.faa'
    write_fasta(new,((h,s) for h,s in seqs.items() if h in missing))
    new_dom=d/'new_Pfam.domtbl'
    new_stdout=d/'new_Pfam.stdout'
    done_pfam=d/'_PFAM.json'
    if not complete(done_pfam):
        if missing:
            logcmd(['hmmscan','--cpu','3','--cut_ga','--noali','--domtblout',str(new_dom),str(PFAM),str(new)],
                new_stdout,d/'hmmscan.log')
        else:
            new_dom.write_text('')
            new_stdout.write_text('')
        checkpoint(done_pfam,[new,new_dom,new_stdout])
    if missing:
        text=new_stdout.read_text()
        assert text.rstrip().endswith('[ok]') and {l.split()[1] for l in text.splitlines() if l.startswith('Query:')}==missing,marker
    fresh={h:[] for h in missing}
    for h,item,length in domtbl(new_dom,True):
        assert length==len(seqs[h]) and 1<=item[1]<=item[2]<=length
        fresh[h].append(item)
    calls=[]
    domain_rows=[]
    scenario_count=defaultdict(int)
    for h,s in seqs.items():
        full=order(fresh[h]) if h in fresh else cache[h]
        origin='fresh' if h in fresh else provenance.get(h,'P05.3_fresh_reuse')
        for x in full:
            domain_rows.append(dict(sha256=h,accession=x[0],start=x[1],end=x[2],ievalue=x[3],bitscore=x[4],source=origin))
        compatible=[r for r in rules if matches(full,r['ordered_GA'])]
        profile_discrepancy=h in hmm and not compatible
        decisions={}
        target_family_ECs={rule['EC_scope'] for rule in compatible}
        def same_family(a):
            return marker!='UM008' or not compatible or ref[a['sseqid']]['enzyme_EC'] in target_family_ECs
        for scenario in SCENARIOS:
            pp=[(float(a['bitscore']),a['sseqid']) for a in scores[h] if
                ref[a['sseqid']]['family_role']=='target' and same_family(a) and passing(a,rules[0],scenario)]
            dd=[(float(a['bitscore']),a['sseqid']) for a in scores[h] if
                ref[a['sseqid']]['family_role']=='differential' and passing(a,rules[0],scenario)]
            p,q=max(pp,default=(0,''))
            f,r=max(dd,default=(0,''))
            margin=float(rules[0]['min_margin_bits'])+SCENARIOS[scenario][3]
            if profile_discrepancy:
                state='conflict'
            elif compatible and p and p-f>=margin:
                state='family_supported'
            elif (p and f and abs(p-f)<margin) or (compatible and f and f-p>=margin):
                state='conflict'
            elif p or compatible or 'positive_BLAST_segment' in sources[h]:
                state='partial_or_insufficient'
            elif f:
                state='differential_only'
            else:
                state='unsupported'
            decisions[scenario]=state
            scenario_count[scenario,state]+=1
            if scenario=='baseline':
                best=(p,q,f,r)
        p,q,f,r=best
        state=decisions['baseline']
        family=';'.join(sorted({rule['family'] for rule in compatible})) if compatible else ''
        if marker=='UM008' and compatible:
            assert len(compatible)==1,(marker,h)
        if state=='family_supported' and q and marker!='UM008':
            from_ref=ref[q]['family_label']
            if from_ref in {rule['family'] for rule in compatible}:
                family=from_ref
        calls.append(dict(marker_id=marker,sha256=h,length=len(s),sources=';'.join(sorted(sources[h])),
            classification=state,evidence='E3' if state=='family_supported' else 'E4' if state in
             {'conflict','partial_or_insufficient'} else 'E5',family=family,specific_function='unresolved',
            positive_ref=q,positive_bits=p,differential_ref=r,differential_bits=f,
            ordered_GA=';'.join(f'{x[0]}:{x[1]}-{x[2]}' for x in full),Pfam_source=origin,
            relaxed=decisions['relaxed'],strict=decisions['strict']))
    tsv(d/'classifications.tsv',list(calls[0]),calls)
    tsv(d/'domains.tsv',['sha256','accession','start','end','ievalue','bitscore','source'],domain_rows)
    tsv(d/'sensitivity.tsv',['marker_id','scenario','classification','unique_sequences'],
        (dict(marker_id=marker,scenario=a,classification=b,unique_sequences=n) for (a,b),n in sorted(scenario_count.items())))
    metrics=dict(marker_id=marker,references=len(ref),blast_HSP=sum(map(len,by_hash.values())),
        database_targets=db['unique'],max_subjects_per_query=validate_blast(raw,ref,db['unique']),
        targeted_GA_sequences=len(hmm),sequences=len(calls),Pfam_fresh=len(fresh),original_unique=len(orig),
        supported=sum(r['classification']=='family_supported' for r in calls))
    (d/'summary.json').write_text(json.dumps(metrics,indent=2)+'\n')
    checkpoint(done,[d/f for f in ('_DISCOVERY.json','_PFAM.json','classifications.tsv','domains.tsv','sensitivity.tsv','summary.json','candidate_sequences.faa','candidate_vs_panel.tsv')])
    print(metrics,flush=True)

def validate_blast(raw,ref,dbcount):
    pairs=defaultdict(set)
    for r in blast_rows(raw):
        q,s=r['qseqid'],r['sseqid']
        assert int(r['qlen'])==int(ref[q]['sequence_length'])
        assert 1<=int(r['qstart'])<=int(r['qend'])<=int(r['qlen'])
        assert 1<=int(r['sstart'])<=int(r['send'])<=int(r['slen'])
        pairs[q].add(s)
    max_count=max(map(len,pairs.values()),default=0)
    assert max_count<=dbcount
    return max_count

def load_fresh_cache(marker):
    result={}
    for other in sorted((ROOT/'markers').glob('UM*')):
        if other.name==marker or not (other/'_SUCCESS.json').is_file():
            continue
        assert complete(other/'_PFAM.json'),other.name
        for h,_ in fasta(other/'novel_to_Pfam.faa'):
            result.setdefault(h,[])
        for h,x,_ in domtbl(other/'new_Pfam.domtbl',True):
            result[h].append(x)
    return {h:order(xs) for h,xs in result.items()}

if __name__=='__main__':
    main(sys.argv[1])

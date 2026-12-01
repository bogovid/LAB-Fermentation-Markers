import csv
from collections import defaultdict
from itertools import groupby
from pathlib import Path
import subprocess
import tempfile
from io_tools import tsv,write,sha,digest,fasta_index,verify_package,fail_if

BLAST='query subject identity_pct alignment_length query_length subject_length qstart qend sstart send evalue bitscore q_HSP_pct s_HSP_pct q_pair_pct s_pair_pct'.split()
DOM=('model accession model_length protein query_accession protein_length full_evalue full_bitscore full_bias index count '
     'conditional_evalue independent_evalue domain_bitscore domain_bias hmm_start hmm_end ali_start ali_end env_start env_end '
     'accuracy description model_coverage protein_coverage').split()
ARCH=['Protein_ID','architecture','domain_intervals','configured_architectures','has_GA_hit']
GROUP=['identity_pct','min_bidirectional_coverage_pct','grouping_evalue','group_id','Protein_ID','group_sequences']

def cmd(out,name,argv):
    with (out/f'{name}.log').open('w') as f:
        import shlex
        f.write(shlex.join(map(str,argv))+'\n')
        f.flush()
        subprocess.run(list(map(str,argv)),stdout=f,stderr=subprocess.STDOUT,check=True)

def unionlen(spans):
    total=end=0
    for a,b in sorted(spans):
        total+=max(0,b-max(end,a-1))
        end=max(end,b)
    return total

def blast(out,tmp,label,query,subject,threads,evalue,ids,subjects):
    db=tmp/label
    raw=tmp/(label+'.tsv')
    cmd(out,label+'_makeblastdb',['makeblastdb','-in',subject,'-dbtype','prot','-out',db])
    cmd(out,label+'_blastp',['blastp','-query',query,'-db',db,'-seg','yes','-comp_based_stats','2','-evalue',evalue,
        '-num_threads',threads,'-max_target_seqs',max(10000,len(subjects)),'-outfmt',
        '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore','-out',raw])
    pairs,hits,seen=0,0,set()
    with raw.open() as f,(out/(label+'.tsv')).open('w',newline='') as d:
        w=csv.writer(d,delimiter='\t',lineterminator='\n')
        w.writerow(BLAST)
        for (q,s),rows in groupby(csv.reader(f,delimiter='\t'),lambda x:x[:2]):
            rows=list(rows)
            pairs+=1
            hits+=len(rows)
            if q==s and any(float(x[2])==100 for x in rows): seen.add(q)
            qspan=unionlen((int(r[6]),int(r[7])) for r in rows)
            sspan=unionlen((int(r[8]),int(r[9])) for r in rows)
            for r in rows:
                ql,sl,a,b,c,e=map(int,r[4:10])
                fail_if(ql!=len(ids[q]) or sl!=len(subjects[s]) or not(1<=a<=b<=ql and 1<=c<=e<=sl),
                        f'BLAST coordinate/length mismatch {q}/{s}')
                w.writerow(r+[f'{100*(b-a+1)/ql:.6f}',f'{100*(e-c+1)/sl:.6f}',f'{100*qspan/ql:.6f}',f'{100*sspan/sl:.6f}'])
    return dict(HSPs=hits,pairs=pairs,self_matches=len(seen))

def read_dom(path):
    for line in path.read_text().splitlines():
        if line and not line.startswith('#'):
            row=dict(zip(DOM[:23],line.split(maxsplit=22)))
            row['model_coverage']=(int(row['hmm_end'])-int(row['hmm_start'])+1)/int(row['model_length'])
            row['protein_coverage']=(int(row['ali_end'])-int(row['ali_start'])+1)/int(row['protein_length'])
            yield row

def pfam(ctx,out,query,ids):
    config=ctx.config['pfam']
    reuse=ctx.marker.get('verified_pfam') if not ctx.args.fresh_pfam else None
    if not ids: return [],'empty_input'
    if reuse:
        package=ctx.path(reuse['package'])
        verify_package(package)
        table=ctx.path(reuse['table'])
        manifest={(package/name).resolve() for line in (package/'SHA256SUMS.txt').read_text().splitlines()
                  for _,name in [line.split('  ',1)]}
        fail_if(table not in manifest,'Reuse table not covered by package checksums')
        fail_if(reuse['version']!=config['version'] or reuse['options']!='--cut_ga' or reuse['database_sha256']!=config['sha256'],
                'Reuse Pfam signature mismatch')
        old=fasta_index(ctx.path(reuse['fasta']))
        reverse={digest(seq):key for key,seq in ids.items()}
        fail_if({digest(s) for s in old.values()}!=set(reverse) or len(old)!=len(ids),'Reuse Pfam input differs in exact AA content')
        rows=[]
        for r in tsv(table):
            if r['dataset']=='candidate':
                r['protein']=reverse[digest(old[r['protein']])]
                rows.append({k:r[k] for k in DOM})
        return rows,'verified_package_reuse'
    db=ctx.path(config['path'])
    fail_if(sha(db)!=config['sha256'],'Unexpected Pfam HMM database hash')
    for ext,expected in config.get('index_sha256',{}).items():
        fail_if(sha(Path(str(db)+ext))!=expected,f'Unexpected Pfam index hash {ext}')
    cmd(out,'pfam_scan',['hmmscan','--cpu',ctx.threads,'--cut_ga','--domtblout',out/'pfam.domtbl',db,query])
    text=(out/'pfam_scan.log').read_text()
    actual={line.split()[1] for line in text.splitlines() if line.startswith('Query:')}
    fail_if(actual!=set(ids) or not (out/'pfam.domtbl').read_text().rstrip().endswith('# [ok]'),'Incomplete Pfam scan')
    return list(read_dom(out/'pfam.domtbl')),'fresh_hmmscan'

def groups(path, ids, thresholds, ev):
    for identity,coverage in thresholds:
        parent={key:key for key in ids}
        def find(key):
            while parent[key]!=key:
                parent[key]=parent[parent[key]]
                key=parent[key]
            return key
        directions=set()
        for h in tsv(path):
            a,b=h['query'],h['subject']
            if a==b or float(h['evalue'])>ev or float(h['identity_pct'])<identity: continue
            qcov=100*(int(h['qend'])-int(h['qstart'])+1)/int(h['query_length'])
            scov=100*(int(h['send'])-int(h['sstart'])+1)/int(h['subject_length'])
            if min(qcov,scov)<coverage: continue
            if (b,a) in directions:
                ra,rb=sorted((find(a),find(b)))
                parent[rb]=ra
                directions.remove((b,a))
            else: directions.add((a,b))
        cc=defaultdict(list)
        for key in ids: cc[find(key)].append(key)
        for i,(root,members) in enumerate(sorted(cc.items()),1):
            for key in sorted(members):
                yield dict(identity_pct=identity,min_bidirectional_coverage_pct=coverage,grouping_evalue=ev,
                           group_id=f'I{identity}_C{coverage}_{i:04}',Protein_ID=key,group_sequences=len(members))

def validate_panel(ctx,config):
    package=ctx.path(config['package'])
    verify_package(package)
    covered={(package/name).resolve() for line in (package/'SHA256SUMS.txt').read_text().splitlines()
             for _,name in [line.split('  ',1)]}
    fasta=ctx.path(config['fasta'])
    meta=ctx.path(config['metadata'])
    fail_if(not {fasta,meta} <= covered,'Reference panel files not in package manifest')
    refs=fasta_index(fasta)
    metadata=list(tsv(meta))
    fail_if(len(metadata)!=len(refs) or {r['Reference_ID'] for r in metadata}!=set(refs),'Reference registry ID mismatch')
    for r in metadata:
        key=r['Reference_ID']
        fail_if(digest(refs[key])!=r['sequence_SHA256'] or len(refs[key])!=int(r['expected_aa'])
                or not r['evidence_level'] or not r['Accession'],f'Unverified reference {key}')
    return fasta,refs

def run(ctx,out):
    query=ctx.output('P01')/'unique_proteins.faa'
    ids=fasta_index(query)
    th=ctx.marker['thresholds']
    # BLAST and HMMER commands are independent; execute sequentially within a marker to bound memory.
    panel=ctx.marker.get('reference_panel')
    refdata=validate_panel(ctx,panel) if panel else None
    with tempfile.TemporaryDirectory(dir=out) as scratch:
        tmp=Path(scratch)
        if ids:
            aa=blast(out,tmp,'all_vs_all',query,query,ctx.threads,th['report_evalue'],ids,ids)
        else:
            write(out/'all_vs_all.tsv',[],BLAST)
            aa=dict(HSPs=0,pairs=0,self_matches=0)
        if ids and refdata:
            fa,refs=refdata
            ref=blast(out,tmp,'reference_blast',query,fa,ctx.threads,th['report_evalue'],ids,refs)
        else:
            write(out/'reference_blast.tsv',[],BLAST)
            ref=dict(HSPs=0,pairs=0,self_matches=0)
    domains,mode=pfam(ctx,out,query,ids)
    existing=defaultdict(list)
    for row in domains:
        key=row['protein']
        fail_if(key not in ids or len(ids[key])!=int(row['protein_length']) or
                not 1<=int(row['ali_start'])<=int(row['ali_end'])<=len(ids[key]) or
                not 1<=int(row['hmm_start'])<=int(row['hmm_end'])<=int(row['model_length']),
                f'Invalid domain record {key}')
        existing[key].append(row)
    write(out/'pfam_hits.tsv',domains,DOM)
    architectures=[]
    for key in sorted(ids):
        ordered=sorted(existing.get(key,[]),key=lambda r:(int(r['ali_start']),int(r['ali_end']),r['accession']))
        signatures=[r['accession'] for r in ordered]
        unversioned=[x.split('.')[0] for x in signatures]
        labels=[]
        for spec in ctx.marker.get('architectures',[]):
            hits=iter(unversioned)
            if all(any(x==expected for x in hits) for expected in spec['ordered']): labels.append(spec['label'])
        architectures.append(dict(Protein_ID=key,architecture=';'.join(signatures) or 'NO_GA_HIT',
            domain_intervals=';'.join(f"{r['accession']}:{r['ali_start']}-{r['ali_end']}" for r in ordered),
            configured_architectures=';'.join(labels),has_GA_hit=int(bool(ordered))))
    write(out/'architectures.tsv',architectures,ARCH)
    grouped=list(groups(out/'all_vs_all.tsv',ids,th['group_identity_coverage'],th['grouping_evalue']))
    fail_if(len(grouped)!=len(ids)*len(th['group_identity_coverage']),'Grouping incomplete')
    write(out/'sequence_groups.tsv',grouped,GROUP)
    return dict(input_sequences=len(ids),all_vs_all=aa, reference_blast=ref,reference_status='validated' if refdata else 'no_validated_panel',
                Pfam_mode=mode,Pfam_release=ctx.config['pfam']['version'],GA_hits=len(domains),no_GA_hit=len(ids)-len(existing),
                all_vs_all_missing_self=len(ids)-aa['self_matches'])

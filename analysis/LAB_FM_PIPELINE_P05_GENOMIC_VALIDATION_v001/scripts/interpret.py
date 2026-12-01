from collections import defaultdict
from urllib.parse import unquote
from common import *
from search import hits,COLS
P=HOME/'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001'
# The cohort was annotated with bacterial translation table 11.
BASES='TCAG'
GENCODE=dict(zip((a+b+c for a in BASES for b in BASES for c in BASES),
    'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',strict=True))
STOPS={'TAA','TAG','TGA'}
STARTS={'ATG','GTG','TTG','CTG','ATT','ATC','ATA'}

def rc(s):
    return s.translate(str.maketrans('ACGTRYMKBDHVN','TGCAYRKMVHDBN'))[::-1]

def aa(s):
    return ''.join(GENCODE.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def gff(path):
    idx=defaultdict(list)
    with path.open() as f:
        for line in f:
            if line.startswith('##FASTA'): break
            if line.startswith('#') or not line.strip(): continue
            a=line.rstrip().split('\t')
            if a[2]!='CDS': continue
            tags={k:unquote(v) for k,v in (x.split('=',1) for x in a[8].split(';') if '=' in x)}
            idx[a[0]].append((int(a[3]),int(a[4]),a[6],int(a[7]),tags.get('locus_tag',tags.get('ID','')),tags.get('product','')))
    return idx

def intervals(hit,seq,idx,ffn,faa):
    lo,hi=sorted(map(int,(hit['sstart'],hit['send'])))
    reverse=int(hit['sframe'])<0
    strand='-' if reverse else '+'
    n=len(seq)
    oriented=rc(seq) if reverse else seq
    u,v=(n-hi,n-lo+1) if reverse else (lo-1,hi)
    assert (u-abs(int(hit['sframe']))+1)%3==0 and (v-u)%3==0,hit
    matches=[]
    for c,d,st,phase,locus,product in idx:
        overlap=max(0,min(hi,d)-max(lo,c)+1)
        if overlap:
            frame=(n-d+phase if st=='-' else c-1+phase)%3
            same=st==strand and frame==u%3
            matches.append((same,overlap,c,d,locus,product))
    overlaps=';'.join(f'{locus}:{ov}nt:{"same_frame" if same else "other_frame"}' for same,ov,_,_,locus,_ in sorted(matches,reverse=True))
    matched=max((x for x in matches if x[0] and x[1]>=.8*(hi-lo+1)),default=None)
    start=u
    while start>=3 and oriented[start-3:start] not in STOPS: start-=3
    end=v
    while end+3<=n and oriented[end:end+3] not in STOPS: end+=3
    stop=oriented[end:end+3] in STOPS
    starts=[i for i in range(start,u+1,3) if oriented[i:i+3] in STARTS]
    left=starts[0] if starts else start
    code=oriented[left:end]
    protein=aa(code)
    if starts and protein: protein='M'+protein[1:]
    a,b=(n-end+1,n-left) if reverse else (left+1,end)
    role='bounded_candidate_ORF' if starts and stop and '*' not in protein and 'X' not in protein else 'unbounded_or_partial_ORF'
    locus=product=ffn_hash=faa_hash=annot_consistency=''
    if matched is not None:
        _,_,c,d,locus,product=matched
        cds=seq[c-1:d]
        cds=rc(cds) if reverse else cds
        record_ffn=ffn.get(locus,'')
        record_faa=faa.get(locus,'')
        ffn_hash=digest(record_ffn) if record_ffn else ''
        faa_hash=digest(record_faa) if record_faa else ''
        transl=aa(cds).rstrip('*')
        if transl and cds[:3] in STARTS: transl='M'+transl[1:]
        annot_consistency='FNA_FFN_FAA_match' if cds==record_ffn and transl==record_faa else 'annotated_translation_review'
        if annot_consistency=='FNA_FFN_FAA_match':
            protein=record_faa
            a,b=c,d
            role='existing_CDS'
    at_edge=min(lo-1,n-hi)<=30 or min(a-1,n-b)<=30
    return dict(strand=strand,overlap_GFF=overlaps,best_locus=locus,product=product,FFN_sha256=ffn_hash,
        FAA_sha256=faa_hash,annotation_consistency=annot_consistency,ORF_start=a,ORF_end=b,
        ORF_type=role,upstream_stop=int(start>=3),downstream_stop=int(stop),possible_start_count=len(starts),
        contig_edge=int(at_edge),ORF_AA=len(protein)),protein

def main():
    tg=list(rows(ROOT/'GENOMIC_VALIDATION_TARGETS.tsv'))
    refs={r['blast_id']:r for r in rows(CAL/'ALL28_FINAL_REFERENCE_METADATA.tsv')}
    roles={(r['marker_id'],r['reference_id']):r['family_role'] for r in rows(CAL/'ALL28_REFERENCE_EVIDENCE_LEVELS.tsv')}
    all_hits=[]
    seqs={}
    for r in tg:
        m,g=r['marker_id'],r['Genome_ID']
        d=ROOT/'raw'/f'{m}_{g}'
        assert complete(d/'_SUCCESS.json')
        paths={ext:Path(r[ext]) for ext in ('fna','gff','ffn','faa')}
        assert all(sha(p)==r[ext+'_sha256'] for ext,p in paths.items())
        contigs={h.split()[0]:s.upper() for h,s in fasta(paths['fna'])}
        assert all(not set(s)-set('ACGTRYMKBDHVNWS') for s in contigs.values())
        ffns={h.split()[0]:s.upper() for h,s in fasta(paths['ffn'])}
        faas={h.split()[0]:s for h,s in fasta(paths['faa'])}
        idx=gff(paths['gff'])
        assert set(idx)<=contigs.keys()
        for i,hit in enumerate(hits(d/'tblastn.tsv'),1):
            ref=refs[hit['qseqid']]
            assert ref['marker_id']==m and int(hit['qlen'])==int(ref['sequence_length'])
            cov=(int(hit['qend'])-int(hit['qstart'])+1)/int(hit['qlen'])
            row=dict(marker_id=m,marker=r['marker'],Genome_ID=g,hit_id=f'{m}_{g}_{i}',
                **hit,query_coverage=round(cov,6),reference_role=roles[(m,ref['reference_id'])],strand='+' if int(hit['sframe'])>0 else '-')
            all_hits.append(row)
            if float(hit['bitscore'])>=45 and int(hit['length'])>=30 and float(hit['evalue'])<=.001:
                loc,seq=intervals(hit,contigs[hit['sseqid']],idx[hit['sseqid']],ffns,faas)
                row.update(loc)
                if seq:
                    h=digest(seq)
                    row['ORF_sha256']=h
                    if row['reference_role']=='target':
                        seqs[m,h]=seq
    rawfields=list(all_hits[0])
    rawfields=rawfields[:rawfields.index('strand')+1]
    tsv(ROOT/'TBLASTN_RAW_RESULTS.tsv',rawfields,({k:r[k] for k in rawfields} for r in all_hits))
    eval_orfs(tg,refs,roles,all_hits,seqs,rawfields)
    split_evidence(all_hits)

def eval_orfs(tg,refs,roles,all_hits,seqs,rawfields):
    rules=defaultdict(list)
    for r in rows(CAL/'ALL28_FAMILY_CRITERIA.tsv'): rules[r['marker_id']].append(r)
    scores={}
    for m in sorted({m for m,_ in seqs}):
        d=ROOT/'raw'/f'{m}_orf_eval'
        d.mkdir(exist_ok=True)
        fa=d/'ORFs.faa'
        write_fasta(fa,((h,s) for (k,h),s in sorted(seqs.items()) if k==m))
        out=d/'blastp.tsv'
        done=d/'_SUCCESS.json'
        if not complete(done):
            db=d/'panel'
            logcmd(['makeblastdb','-in',str(CAL/'panels'/f'{m}.faa'),'-dbtype','prot','-out',str(db)],None,d/'makeblastdb.log')
            logcmd(['blastp','-query',str(fa),'-db',str(db),'-seg','yes','-comp_based_stats','2','-evalue','.001','-max_target_seqs','1000',
                '-num_threads','4','-outfmt','6 qseqid sseqid pident qlen slen qstart qend sstart send evalue bitscore'],
                out,d/'blastp.log')
            checkpoint(done,[fa,out])
        b=defaultdict(lambda:{'target':(0,''),'differential':(0,'')})
        rule=rules[m][0]
        for line in out.read_text().splitlines():
            q,s,ident,ql,sl,qs,qe,ss,se,e,bit=line.split('\t')
            if (float(ident)<float(rule['identity_pct']) or (int(qe)-int(qs)+1)/int(ql)<float(rule['min_q_coverage'])
                or (int(se)-int(ss)+1)/int(sl)<float(rule['min_s_coverage']) or float(e)>float(rule['evalue'])): continue
            role=roles[m,refs[s]['reference_id']]
            if role in b[q]:
                b[q][role]=max(b[q][role],(float(bit),s))
        scores.update({(m,h):res for h,res in b.items()})
    needed={h:s for (m,h),s in seqs.items() if scores.get((m,h),{}).get('target',(0,''))[0]>0}
    profiles,pfam_source=domains(needed)
    extras='overlap_GFF best_locus product FFN_sha256 FAA_sha256 annotation_consistency ORF_start ORF_end ORF_type upstream_stop downstream_stop possible_start_count contig_edge ORF_AA ORF_sha256 positive_bits positive_reference differential_bits differential_reference GA ordered_domains genomic_classification evidence'.split()
    out=[]
    for r in all_hits:
        key=r['marker_id'],r.get('ORF_sha256','')
        m,h=key
        details=scores.get(key,{})
        p,pr=details.get('target',(0,''))
        d,dr=details.get('differential',(0,''))
        profile=profiles.get(h,[])
        core=any(compatible(profile,t['ordered_GA']) for t in rules[m])
        qualified=p>0 and p-d>=float(rules[m][0]['min_margin_bits']) and core
        valid_ORF=r.get('ORF_type') in ('existing_CDS','bounded_candidate_ORF')
        genus_status='weak_local_hit'
        ev='E5'
        if r['reference_role']=='target' and h:
            ev='E4'
            if qualified and valid_ORF:
                genus_status=('target_existing_CDS_E3' if r['ORF_type']=='existing_CDS' else
                    'overlapping_ORF_E3_review' if r.get('overlap_GFF') else 'candidate_missed_CDS_E3')
                ev='E4' if genus_status=='overlapping_ORF_E3_review' else 'E3'
            elif r.get('contig_edge')==1:
                genus_status='possible_contig_edge_fragment'
            elif p and d and p-d<float(rules[m][0]['min_margin_bits']):
                genus_status='competing_reference_evidence'
            elif r.get('ORF_type')=='unbounded_or_partial_ORF':
                genus_status='possible_partial_ORF'
            elif float(r['query_coverage'])<float(rules[m][0]['min_s_coverage']):
                genus_status='partial_reference_coverage'
            else:
                genus_status='target_homology_unresolved'
        elif r['reference_role']=='differential' and h:
            genus_status='differential_local_homology'
        r.update(positive_bits=p,positive_reference=pr,differential_bits=d,differential_reference=dr,
            GA=pfam_source.get(h,''),ordered_domains=';'.join(f'{x}:{y}-{z}' for x,y,z in profile),
            genomic_classification=genus_status,evidence=ev)
        out.append({k:r.get(k,'') for k in rawfields+extras})
    tsv(ROOT/'GENOMIC_HIT_CLASSIFICATION.tsv',rawfields+extras,out)
    candidates={}
    for r in out:
        if r['genomic_classification']=='candidate_missed_CDS_E3':
            key=tuple(r[k] for k in ('marker_id','Genome_ID','sseqid','strand','ORF_start','ORF_end'))
            if key not in candidates or float(r['bitscore'])>float(candidates[key]['bitscore']): candidates[key]=r
    tsv(ROOT/'POTENTIALLY_MISSED_CDS.tsv',rawfields+extras,candidates.values())
    print('PASS',len(tg),'targets',len(all_hits),'HSPs',len(needed),'full positive alignments',len(candidates),'candidate missed ORFs')

def split_evidence(all_hits):
    groups=defaultdict(list)
    for r in all_hits:
        if (r['reference_role']=='target' and float(r['pident'])>=40 and float(r['evalue'])<=1e-10
                and float(r['query_coverage'])>=.20):
            key=tuple(r[k] for k in ('marker_id','Genome_ID','sseqid','strand','qseqid'))
            groups[key].append(r)
    result=[]
    for key,group in sorted(groups.items()):
        group.sort(key=lambda r:int(r['qstart']))
        for i,a in enumerate(group):
            for b in group[i+1:]:
                if a['sframe']==b['sframe']: continue
                qgap=int(b['qstart'])-int(a['qend'])-1
                if not -30<=qgap<=60: continue
                qcov=(int(a['qend'])-int(a['qstart'])+1+int(b['qend'])-int(b['qstart'])+1+min(qgap,0))/int(a['qlen'])
                gap=(int(b['sstart'])-int(a['send']))*(1 if key[3]=='+' else -1)-1
                if qcov<.75 or not -90<=gap<=90: continue
                result.append(dict(zip(('marker_id','Genome_ID','contig','strand','query'),key))|
                    dict(first_hit=a['hit_id'],second_hit=b['hit_id'],first_locus=a.get('best_locus',''),
                    second_locus=b.get('best_locus',''),first_start=a['sstart'],first_end=a['send'],
                    second_start=b['sstart'],second_end=b['send'],first_frame=a['sframe'],second_frame=b['sframe'],
                    union_qcov=round(qcov,5),signed_genomic_gap_nt=gap,
                    interpretation='adjacent different reading frames; possible interruption; requires independent verification'))
    fields='marker_id Genome_ID contig strand query first_hit second_hit first_locus second_locus first_start first_end second_start second_end first_frame second_frame union_qcov signed_genomic_gap_nt interpretation'.split()
    tsv(ROOT/'GENOMIC_SPLIT_HIT_REVIEW.tsv',fields,result)

def compatible(domain,rule):
    acc=[a.split('.')[0] for a,_,_ in domain]
    for option in rule.split('|'):
        it=iter(acc)
        if all(any(x==a for x in it) for a in option.split(';')): return True
    return False

def domains(needed):
    cache={}
    sources={}
    for f in sorted((P/'markers').glob('UM*/classifications.tsv')):
        for r in rows(f):
            h=r['sha256']
            if h not in needed: continue
            ds=[]
            for x in filter(None,r['ordered_GA'].split(';')):
                a,span=x.split(':')
                b,c=map(int,span.split('-'))
                ds.append((a,b,c))
            if h in cache: assert cache[h]==ds,(h,f)
            cache[h]=ds
            sources[h]='P05.3_exact_SHA256'
    remaining=needed.keys()-cache.keys()
    if not remaining: return cache,sources
    d=ROOT/'raw/Pfam_ORFs'
    d.mkdir(exist_ok=True)
    fa=d/'translated_new.faa'
    write_fasta(fa,((h,needed[h]) for h in sorted(remaining)))
    out=d/'hits.domtbl'
    stdout=d/'hmmscan.stdout'
    done=d/'_SUCCESS.json'
    if not complete(done):
        logcmd(['hmmscan','--cpu','3','--cut_ga','--noali','--domtblout',str(out),str(PFAM),str(fa)],stdout,d/'hmmscan.log')
        checkpoint(done,[fa,out,stdout])
    assert stdout.read_text().rstrip().endswith('[ok]')
    assert {l.split()[1] for l in stdout.read_text().splitlines() if l.startswith('Query:')}==remaining
    for h in remaining:
        cache[h]=[]
        sources[h]='Pfam-A_38.2_new'
    for l in out.read_text().splitlines():
        if l.startswith('#'): continue
        x=l.split(maxsplit=22)
        h=x[3]
        assert 1<=int(x[17])<=int(x[18])<=len(needed[h])
        cache[h].append((x[1],int(x[17]),int(x[18])))
    for h in remaining: cache[h].sort(key=lambda x:(x[1],x[2],x[0]))
    return cache,sources

if __name__=='__main__': main()

from collections import Counter,defaultdict
from common import *
import sys
P=HOME/'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001'
G=HOME/'LAB_FM_PIPELINE_P05_GENOMIC_VALIDATION_v001'
LP='Lactiplantibacillus plantarum'
AA_CODE=dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
    'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',strict=True))

def raw_fasta(p):
    result=dict(fasta(p))
    assert len(result)==sum(1 for _ in fasta(p)),p
    return result

def architecture(r):
    return ';'.join(x.split('.')[0] for x in r['ordered_GA'].split(';') if x)

def verify_cds(dna, aa):
    if len(dna)%3:
        return 'length_modulo_3'
    translated=''.join(AA_CODE.get(dna[i:i+3],'X') for i in range(0,len(dna),3)).removesuffix('*')
    if translated==aa:
        return 'exact'
    if translated[1:]==aa[1:] and aa.startswith('M') and dna[:3] in {'GTG','TTG','CTG','ATT','ATC','ATA','ATG'}:
        return 'alternative_start'
    return 'translation_mismatch'

def groups(m,seqs,strata,d,scope):
    name=d/f'{m}.{scope}'
    ids=sorted(seqs)
    file=name.with_suffix(name.suffix+'.faa')
    write_fasta(file,((h,seqs[h]) for h in ids))
    out=name.with_suffix(name.suffix+'.blast.tsv')
    ch=name.with_suffix(name.suffix+'.json')
    if not complete(ch):
        db=str(name)+'.db'
        logcmd(['makeblastdb','-in',str(file),'-dbtype','prot','-out',db],None,d/f'{m}.{scope}.makeblastdb.log')
        logcmd(['blastp','-query',str(file),'-db',db,'-max_target_seqs',str(max(1,len(ids))),'-num_threads','4',
            '-evalue','1e-5','-outfmt','6 qseqid sseqid pident qlen slen qstart qend sstart send bitscore'],
            out,d/f'{m}.{scope}.blast.log')
        checkpoint(ch,[file,out])
    res={}
    for cutoff in (90,95):
        parent={k:k for k in ids}
        def root(k):
            while k!=parent[k]:
                parent[k]=parent[parent[k]]
                k=parent[k]
            return k
        for line in out.read_text().splitlines():
            q,s,ident,ql,sl,qs,qe,ss,se,_=line.split('\t')
            if (float(ident)>=cutoff and (int(qe)-int(qs)+1)/int(ql)>=.80 and
                    (int(se)-int(ss)+1)/int(sl)>=.80 and strata[q]==strata[s]):
                a,b=sorted((root(q),root(s)))
                parent[b]=a
        res[cutoff]={k:root(k) for k in ids}
    return res

def main(smoke=False):
    dest=ROOT/'tests/diversity' if smoke else ROOT/'results/diversity'
    dest.mkdir(exist_ok=True,parents=True)
    cohort={r['Genome_ID']:r for r in rows(BASE/'config/cohort.tsv')}
    integ=list(rows(G/'ALL28_INTEGRATED_EVIDENCE.tsv'))
    assert len(cohort)==507 and sum(r['Species_current']==LP for r in cohort.values())==411
    assert len(integ)==14196 and all(r['family_state']==r['final_family_state'] for r in integ)
    candidates=list(rows(P/'ALL28_CANDIDATE_CLASSIFICATION.tsv'))
    good=[r for r in candidates if r['evidence']=='E3' and r['classification']=='family_supported']
    assert len(good)==23126 and len({(r['marker_id'],r['Protein_ID']) for r in good})==len(good)
    assert {(r['marker_id'],r['Genome_ID']) for r in good}=={(r['marker_id'],r['Genome_ID']) for r in integ if r['final_family_state']=='supported'}
    if smoke:
        good=[r for r in good if r['marker_id']=='UM005' and r['Species_current']==LP][:5]
        assert len(good)==5
    needed=defaultdict(set)
    bym=defaultdict(list)
    for r in good:
        needed[r['Genome_ID']].add(r['locus_tag'])
        bym[r['marker_id']].append(r)
    cache={r['Genome_ID']:r for r in rows(PROD/'config/prokka_cache_manifest.tsv') if r['format']=='ffn'}
    nt={}
    for gid, wanted in needed.items():
        p=Path(cache[gid]['cache'])
        assert sha(p)==cache[gid]['sha256']
        for h,s in fasta(p):
            locus=h.split()[0]
            if locus in wanted:
                key=(gid,locus)
                assert key not in nt
                nt[key]=s.upper()
    mp=[]; stats=[]; lpstats=[]; copies=[]; family=[]; hist=[]; tax=[]
    for m,data in sorted(bym.items()):
        seqs=raw_fasta(P/'markers'/m/'candidate_sequences.faa')
        use={r['Protein_SHA256']:seqs[r['Protein_SHA256']] for r in data}
        assert all(digest(s)==h for h,s in use.items())
        strata={r['Protein_SHA256']:architecture(r) for r in data}
        for r in data:
            h=r['Protein_SHA256']
            dna=nt.get((r['Genome_ID'],r['locus_tag']),'')
            status=verify_cds(dna,use[h]) if dna else 'missing_FFN'
            mp.append({k:r[k] for k in ('marker_id','marker','Genome_ID','Species_current','Genus','Protein_ID','Protein_SHA256','family')}|
                       dict(architecture=strata[h],CDS_SHA256=digest(dna) if status in {'exact','alternative_start'} else '',
                            raw_FFN_sha256=digest(dna) if dna else '',cds_qc=status))
        markername=data[0]['marker']
        marker_map=[r for r in mp if r['marker_id']==m]
        per_scope={}
        for scope in ('all','Lplantarum'):
            gids={g for g,r in cohort.items() if scope=='all' or r['Species_current']==LP}
            sub=[r for r in marker_map if r['Genome_ID'] in gids]
            hs={r['Protein_SHA256'] for r in sub}
            if not hs:
                components={90:{},95:{}}
            else:
                components=groups(m,{h:use[h] for h in hs},strata,dest,scope)
            per_scope[scope]=components
            f=Counter(r['Genome_ID'] for r in sub)
            ncds=len({r['CDS_SHA256'] for r in sub if r['CDS_SHA256']})
            label=dict(marker_id=m,marker=markername,scope=scope,assemblies=len(gids),supported_assemblies=len(f),
                loci=len(sub),unique_AA=len(hs),CDS_variants=ncds,CDS_QC_excluded=sum(not r['CDS_SHA256'] for r in sub),
                groups90=len(set(components[90].values())),groups95=len(set(components[95].values())),
                family_labels=len({r['family'] for r in sub}),
                P05_uncertain_assemblies=sum(r['final_family_state']=='uncertain' and r['marker_id']==m and r['Genome_ID'] in gids for r in integ))
            (stats if scope=='all' else lpstats).append(label)
            for copies_n,n in sorted(Counter(f[g] for g in gids).items()):
                hist.append(dict(marker_id=m,marker=markername,scope=scope,copies=copies_n,assemblies=n))
            for k in sorted({r['family'] for r in sub}):
                rs=[r for r in sub if r['family']==k]
                family.append(dict(marker_id=m,marker=markername,scope=scope,family=k,loci=len(rs),
                    unique_AA=len({r['Protein_SHA256'] for r in rs}),assemblies=len({r['Genome_ID'] for r in rs})))
        for r in marker_map:
            h=r['Protein_SHA256']
            for scope,components in per_scope.items():
                for n,g in components.items(): r[f'{scope}_group{n}']=g.get(h,'') if scope=='all' or r['Species_current']==LP else ''
        tax_groups=defaultdict(list)
        for r in marker_map:
            for level,taxon in [('species',r['Species_current']),('genus',r['Genus'])]:
                tax_groups[level,taxon,r['all_group90'],r['all_group95']].append(r)
        for (level,taxon,g90,g95),rr in sorted(tax_groups.items()):
            tax.append(dict(marker_id=m,marker=markername,taxon_level=level,taxon=taxon,group90=g90,
                group95=g95,loci=len(rr),assemblies=len({r['Genome_ID'] for r in rr}),
                unique_AA=len({r['Protein_SHA256'] for r in rr}),
                CDS_variants=len({r['CDS_SHA256'] for r in rr if r['CDS_SHA256']})))
        cc=Counter(r['Genome_ID'] for r in marker_map)
        for g,r in cohort.items():
            copies.append(dict(marker_id=m,marker=markername,Genome_ID=g,Species_current=r['Species_current'],Genus=r['Genus'],supported_loci=cc[g]))
        print(m,'PASS',len(marker_map),'mapped E3 loci',flush=True)
    if not smoke:
        assert len(stats)==len(lpstats)==28 and len(copies)==14196 and len(mp)==23126
        assert sum(r['supported_loci'] for r in copies)==len(mp)
        assert all(sum(r['assemblies'] for r in hist if r['marker_id']==a['marker_id'] and
            r['scope']==a['scope'])==a['assemblies'] for a in stats+lpstats)
    tables={'ALL28_SUPPORTED_SEQUENCE_DIVERSITY':stats,'LPLANTARUM_DIVERSITY_SUMMARY':lpstats,
        'ALL28_SUPPORTED_COPY_NUMBER':copies,'SUPPORTED_COPY_NUMBER_HISTOGRAM':hist,
        'SUPPORTED_LOCUS_VARIANT_MAP':mp,'SUPPORTED_FAMILY_DISTRIBUTION':family,'SUPPORTED_GROUP_TAXON_DISTRIBUTION':tax}
    for name,data in tables.items():
        tsv((dest if smoke else ROOT)/(name+'.tsv'),list(data[0]),data)
    if not smoke:
        uncertain=[r for r in integ if r['final_family_state']!='supported']
        tsv(ROOT/'UNRESOLVED_ASSEMBLIES.tsv',list(uncertain[0]),uncertain)
        unresolved=[r for r in candidates if r['evidence']!='E3']
        tsv(ROOT/'UNRESOLVED_LOCUS_EVIDENCE.tsv',list(unresolved[0]),unresolved)
    print('PASS', 'smoke' if smoke else 'production',len(good),'associations',len(bym),'markers',
          Counter(r['cds_qc'] for r in mp))

if __name__=='__main__': main('--smoke' in sys.argv)

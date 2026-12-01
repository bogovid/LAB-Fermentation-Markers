import re
from collections import Counter, defaultdict
from pathlib import Path
from io_tools import tsv,write,digest,fasta,save_fasta,fail_if

META=['Genome_ID','Accession','Species_current','Genus','Study_group']
LOCI=META+['locus_tag','Locus_ID','Protein_ID','Protein_SHA256','protein_aa','CDS_bp','gene','EC_number','product',
    'detection','GC_ids','FAA_header','QC_flags']
CALLS=META+['original_call','loci','gene_only','EC_only','gene_plus_EC','gene_positive','EC_positive',
    'same_locus','disjoint_nonempty','different_sets','unique_sequences']
GC=META+['GC_id','original_call','candidate_loci']
ASSOC=['Genome_ID','Gene_ID','locus_tag','Prokka_gene','EC_number','product','Evidence']
BASE_AA=set('ACDEFGHIKLMNPQRSTVWY')

def norm(s):
    return re.sub(r'_\d+$','',s.strip()).lower()

def ecset(s):
    return set(filter(None,re.split(r'[/;, ]+',s.strip())))

def run(ctx,out):
    m=ctx.marker
    entries={r['Gene_ID']:(norm(r['Gene_symbol']),ecset(r['EC_number'])) for r in m['entries']}
    mat={r['Genome_ID']:r for r in tsv(ctx.path(ctx.config['original_matrix']),',')}
    baseline=Counter(tuple(r[k] for k in ASSOC) for r in tsv(ctx.path(ctx.config['original_hits'])) if r['Gene_ID'] in entries)
    observed=Counter()
    results,calls,gc_calls=[],[],[]
    unique={}
    duplicate_faa=0
    for i,g in enumerate(ctx.cohort,1):
        gid=g['Genome_ID']
        meta={k:g[k] for k in META}
        candidates={}
        cds_seen=set()
        for r in tsv(ctx.prokka(gid,'tsv')):
            if r['ftype']!='CDS': continue
            tag=r['locus_tag']
            fail_if(not tag or tag in cds_seen,f'Invalid CDS ID {gid}:{tag}')
            cds_seen.add(tag)
            gene,ec=norm(r['gene']),ecset(r['EC_number'])
            assign={}
            for gc,(symbol,ecs) in entries.items():
                a,b=bool(symbol and gene==symbol),bool(ecs&ec)
                if a or b:
                    assign[gc]=(a,b)
                    observed[(gid,gc,tag,r['gene'],r['EC_number'],r['product'],'gene+EC' if a and b else 'gene' if a else 'EC')]+=1
            if assign: candidates[tag]=(r,assign)
        seqs={}
        seen=set()
        for header,seq in fasta(ctx.prokka(gid,'faa')):
            tag=header.split()[0]
            if tag in seen: duplicate_faa+=1
            seen.add(tag)
            if tag in candidates: seqs[tag]=(header,seq)
        fail_if(duplicate_faa or set(seqs)!=set(candidates),f'Invalid FAA join {gid}: missing={sorted(set(candidates)-set(seqs))}, duplicates={duplicate_faa}')
        counts,genes,ecs,gc_counts,proteins=Counter(),set(),set(),Counter(),set()
        for tag,(r,assign) in candidates.items():
            header,seq=seqs[tag]
            fail_if(not seq,f'Empty FAA record {gid}:{tag}')
            h=digest(seq)
            p=f'{ctx.marker_id}_{h}'
            fail_if(p in unique and unique[p]!=seq,f'Hash collision {p}')
            unique[p]=seq
            proteins.add(p)
            a=any(x[0] for x in assign.values())
            b=any(x[1] for x in assign.values())
            if a: genes.add(tag)
            if b: ecs.add(tag)
            kind='gene_plus_EC' if a and b else 'gene_only' if a else 'EC_only'
            counts[kind]+=1
            gc_counts.update(assign.keys())
            aa=len(seq.rstrip('*'))
            cds=int(r['length_bp'])
            flags=[]
            if seq.endswith('*'): flags.append('terminal_stop')
            if '*' in seq.rstrip('*'): flags.append('internal_stop')
            if set(seq.rstrip('*'))-BASE_AA-{'*'}: flags.append('noncanonical_AA')
            if cds not in (aa*3,(aa+1)*3): flags.append('CDS_AA_length_mismatch')
            if re.search(r'\b(partial|fragment|truncated|pseudogene)\b',r['product']+' '+header,re.I): flags.append('partial_annotation')
            results.append(meta|dict(locus_tag=tag,Locus_ID=gid+'|'+tag,Protein_ID=p,Protein_SHA256=h,
                  protein_aa=aa,CDS_bp=cds,gene=r['gene'],EC_number=r['EC_number'],product=r['product'],
                  detection=kind,GC_ids=';'.join(assign),FAA_header=header,QC_flags=';'.join(flags)))
        for gc in entries:
            call=int(gc_counts[gc]>0)
            fail_if(str(call)!=mat[gid][gc],f'Original matrix mismatch {gid}:{gc}')
            gc_calls.append(meta|dict(GC_id=gc,original_call=call,candidate_loci=gc_counts[gc]))
        calls.append(meta|dict(original_call=int(bool(candidates)),loci=len(candidates),
           **{k:counts[k] for k in ('gene_only','EC_only','gene_plus_EC')},
           gene_positive=int(bool(genes)),EC_positive=int(bool(ecs)),same_locus=int(bool(genes&ecs)),
           disjoint_nonempty=int(bool(genes and ecs and not genes&ecs)),different_sets=int(genes!=ecs),unique_sequences=len(proteins)))
        if i%100==0: ctx.log(f'{i}/{len(ctx.cohort)} Prokka archives scanned')
    fail_if(observed!=baseline,f'Original assignment mismatch: added={sum((observed-baseline).values())}, missing={sum((baseline-observed).values())}')
    fail_if(set(mat)!={x['Genome_ID'] for x in ctx.cohort},'Original matrix cohort mismatch')
    write(out/'loci.tsv',results,LOCI)
    write(out/'genome_calls.tsv',calls,CALLS)
    write(out/'catalog_calls.tsv',gc_calls,GC)
    write(out/'negative_genomes.tsv',(x for x in calls if not x['original_call']),CALLS)
    write(out/'copy_number.tsv',calls,CALLS)
    save_fasta(out/'all_proteins.faa',((r['Locus_ID'],unique[r['Protein_ID']]) for r in results))
    save_fasta(out/'unique_proteins.faa',sorted(unique.items()))
    mf=['Locus_ID','Protein_ID','Protein_SHA256','Genome_ID','Accession','Species_current','Genus','detection']
    write(out/'sequence_locus_map.tsv',({k:r[k] for k in mf} for r in results),mf)
    lengths=defaultdict(list)
    for r in results:
        scopes=['all','L_plantarum' if r['Species_current']=='Lactiplantibacillus plantarum' else 'other']
        for scope in scopes:
            for criterion in ('all',r['detection']): lengths[scope,criterion,r['protein_aa']].append(r)
    lf=['scope','detection','protein_aa','loci','sequences','genomes']
    write(out/'length_distribution.tsv',(dict(zip(lf,(s,d,n,len(v),len({r['Protein_ID'] for r in v}),len({r['Genome_ID'] for r in v}))))
          for (s,d,n),v in sorted(lengths.items())),lf)
    return dict(genomes=len(calls), positive=sum(g['original_call'] for g in calls),
                disjoint=sum(x['disjoint_nonempty'] for x in calls), loci=len(results), unique_sequences=len(unique),
                original_GC_associations=sum(observed.values()), matrix_mismatches=0, missing_AA=0,
                flagged_loci=sum(bool(r['QC_flags']) for r in results))

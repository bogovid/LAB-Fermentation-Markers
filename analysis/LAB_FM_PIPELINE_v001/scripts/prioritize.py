from collections import Counter,defaultdict
from statistics import median
from io_tools import fasta,tsv,write,digest,fail_if

FLAGS=['level','Genome_ID','Locus_ID','Protein_ID','flag','evidence','follow_up']
CDS=['Genome_ID','Locus_ID','Protein_ID','CDS_SHA256','CDS_nt','different_CDS_for_same_protein','translation_matches_FAA']
CODE=dict(zip((a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def translate(dna):
    if len(dna)%3: return None
    codons=[dna[n:n+3] for n in range(0,len(dna),3)]
    if not codons: return None
    if codons[0] not in {'ATG','GTG','TTG','CTG','ATT','ATC','ATA'}: return None
    p='M'+''.join(CODE.get(c,'X') for c in codons[1:])
    return p.removesuffix('*')

def selected_cds_records(path,wanted):
    # Prokka FFN stores one FASTA sequence per ID. Split one assembly at a time
    # so each mounted file can be read in a single buffered operation.
    contents=path.read_bytes()
    fail_if(not contents.startswith(b'>'),f'Missing FFN header: {path}')
    for block in (b'\n'+contents).split(b'\n>')[1:]:
        title, sep, payload = block.partition(b'\n')
        if not sep or not title.strip():
            raise ValueError(f'Invalid FFN record in {path}')
        tag = title.split()[0].decode()
        if tag in wanted:
            yield tag,b''.join(payload.split()).decode('ascii')

def run(ctx,out):
    inv,screen=ctx.output('P01'),ctx.output('P02')
    rows=list(tsv(inv/'loci.tsv'))
    calls=list(tsv(inv/'genome_calls.tsv'))
    seqs={h.split()[0]:s for h,s in fasta(inv/'unique_proteins.faa')}
    profiles={r['Protein_ID']:r for r in tsv(screen/'architectures.tsv')}
    seq_profile=Counter(r['architecture'] for r in profiles.values() if r['has_GA_hit']=='1')
    th=ctx.marker['thresholds']
    top=min(seq_profile,key=lambda x:(-seq_profile[x],x),default=None)
    identity,cov=map(float,th['divergent_identity_coverage'])
    groups={r['Protein_ID']:r for r in tsv(screen/'sequence_groups.tsv')
            if (float(r['identity_pct']),float(r['min_bidirectional_coverage_pct']))==(identity,cov)}
    seq_lengths=defaultdict(list)
    for key,group in groups.items(): seq_lengths[group['group_id']].append(len(seqs[key]))
    med={k:median(v) for k,v in seq_lengths.items()}
    flagged=[]
    cds=[]
    def flag(level,label,why,follow,g='',l='',p=''):
        flagged.append(dict(level=level,Genome_ID=g,Locus_ID=l,Protein_ID=p,flag=label,evidence=why,follow_up=follow))
    for x in calls:
        gid=x['Genome_ID']
        if x['original_call']=='0':
            flag('genome','nondetection','No matching original CDS','P06_genomic_context_or_translated_search',gid)
        if x['disjoint_nonempty']=='1':
            flag('genome','annotation_discordance','Gene-rule and EC-rule CDS sets disjoint and nonempty','P05_reference_evidence',gid)
        elif x['different_sets']=='1':
            flag('genome','annotation_sets_differ','Gene and EC rule sets differ','P05_reference_evidence',gid)
        if int(x['loci'])>1:
            flag('genome','candidate_multicopy',x['loci']+' candidate loci','P06_genomic_context',gid)
    for key,p in profiles.items():
        a=p['architecture']
        if a!='NO_GA_HIT' and a!=top and seq_profile[a]>=th['alternative_architecture_min_sequences']:
            flag('sequence','alternative_architecture',a,'P05_domain_review_or_P07_structure_candidate',p=key)
        if ctx.marker.get('architectures') and p['has_GA_hit']=='1' and not p['configured_architectures']:
            flag('sequence','outside_configured_architectures',a,'P05_domain_review',p=key)
        gg=groups[key]
        group=gg['group_id']
        size=int(gg['group_sequences'])
        if len(seqs)>1 and size<=th['divergent_max_group_sequences']:
            flag('sequence','small_similarity_group',f"{group}; {size} sequences; I{identity:g}/C{cov:g}",'P05_reference_or_P07_alignment_review',p=key)
        if size>=3 and len(seqs[key])<th['partial_length_fraction']*med[group]:
            flag('sequence','short_within_group',f"{len(seqs[key])} aa vs group median {med[group]:g}",'P06_CDS_boundary_review',p=key)
    duplicates=Counter(r['Protein_ID'] for r in rows)
    requested=defaultdict(dict)
    for r in rows:
        if r['detection']!='gene_plus_EC':
            flag('locus','single_annotation_criterion',r['detection'],'P05_reference_evidence',r['Genome_ID'],r['Locus_ID'],r['Protein_ID'])
        if r['QC_flags']:
            flag('locus','protein_integrity_signal',r['QC_flags'],'P06_CDS_boundary_review',r['Genome_ID'],r['Locus_ID'],r['Protein_ID'])
        requested[r['Genome_ID']][r['locus_tag']]=r
    per_protein=defaultdict(set)
    for i,(gid,wanted) in enumerate(requested.items(),1):
        found=set()
        for tag,dna in selected_cds_records(ctx.prokka(gid,'ffn'),wanted):
            fail_if(tag in found,f'Duplicate FFN locus {gid}:{tag}')
            found.add(tag)
            x=wanted[tag]
            key=x['Protein_ID']
            norm=dna.upper()
            hash_=digest(norm)
            same=translate(norm)==seqs[key].rstrip('*')
            if same: per_protein[key].add(hash_)
            else: flag('locus','CDS_translation_needs_review',f'{len(norm)} nt','P06_CDS_translation_review',gid,x['Locus_ID'],key)
            cds.append(dict(Genome_ID=gid,Locus_ID=x['Locus_ID'],Protein_ID=key,CDS_SHA256=hash_,CDS_nt=len(norm),
                            translation_matches_FAA=int(same)))
        fail_if(set(wanted)!=found,f'Missing FFN loci {gid}: {sorted(set(wanted)-found)}')
        if i%100==0: ctx.log(f'{i}/{len(requested)} FFN archives scanned')
    for record in cds:
        key=record['Protein_ID']
        record['different_CDS_for_same_protein']=int(len(per_protein[key])>1 and record['translation_matches_FAA'])
    for key,variants in sorted(per_protein.items()):
        if len(variants)>1:
            flag('sequence','different_CDS_same_protein',str(len(variants))+' distinct translated CDS hashes','P06_genomic_context_or_P07_CDS_comparison',p=key)
    write(out/'validation_priorities.tsv',flagged,FLAGS)
    write(out/'CDS_locus_map.tsv',cds,CDS)
    write(out/'flag_counts.tsv',[dict(flag=x,count=n) for x,n in sorted(Counter(x['flag'] for x in flagged).items())],['flag','count'])
    return dict(genomes=len(calls),cds_loci=len(cds),translation_review=sum(not r['translation_matches_FAA'] for r in cds),
                flags=len(flagged),identical_proteins_different_CDS=sum(len(x)>1 for x in per_protein.values()))

from collections import Counter,defaultdict
from io_tools import tsv,write,fail_if

def run(ctx,out):
    loc=list(tsv(ctx.output('P01')/'loci.tsv'))
    calls=list(tsv(ctx.output('P01')/'genome_calls.tsv'))
    arch={x['Protein_ID']:x['architecture'] for x in tsv(ctx.output('P02')/'architectures.tsv')}
    group=list(tsv(ctx.output('P02')/'sequence_groups.tsv'))
    loc_by_genome=defaultdict(list)
    for row in loc: loc_by_genome[row['Genome_ID']].append(row)
    fail_if(set(arch)!={r['Protein_ID'] for r in loc},'Missing P02 architecture record, including NO_GA_HIT')
    subsets=defaultdict(list)
    for row in calls:
        for k in [('cohort','all'),('cohort','L_plantarum' if row['Species_current']=='Lactiplantibacillus plantarum' else 'other'),
                  ('species',row['Species_current']),('genus',row['Genus']),('study_group',row['Study_group'])]:
            subsets[k].append(row)
    by_arch_loc=[]
    overview=[]
    copy=[]
    stats=[]
    for (rank,taxon),tax_calls in sorted(subsets.items()):
        members=[r for g in tax_calls for r in loc_by_genome[g['Genome_ID']]]
        denom=len(tax_calls)
        proteins={r['Protein_ID'] for r in members}
        meta=dict(rank=rank,scope=taxon,genomes_total=denom)
        overview.append(meta|dict(sample_fraction=round(denom/len(calls),8),single_assembly=int(denom==1)))
        counts=Counter(int(g['loci']) for g in tax_calls)
        copy.extend(meta|dict(candidate_copy_number=n,genomes=k) for n,k in sorted(counts.items()))
        stats.append(meta|dict(positive=sum(int(g['original_call']) for g in tax_calls),
            negative=sum(not int(g['original_call']) for g in tax_calls),disjoint_nonempty=sum(int(g['disjoint_nonempty']) for g in tax_calls),
            candidate_loci=len(members),unique_sequences=len(proteins),
            observed_domain_architectures=len({arch[k] for k in proteins}-{'NO_GA_HIT'}),
            sequences_without_GA_hit=sum(arch[k]=='NO_GA_HIT' for k in proteins)))
        profiles=defaultdict(list)
        for row in members: profiles[arch[row['Protein_ID']]].append(row)
        for k,v in sorted(profiles.items()):
            by_arch_loc.append(meta|dict(architecture=k,unique_sequences=len({r['Protein_ID'] for r in v}),loci=len(v),
                                        genomes=len({r['Genome_ID'] for r in v})))
    groups=[]
    for x in group:
        groups.append(x)
    grouped=defaultdict(set)
    for x in groups: grouped[x['identity_pct'],x['min_bidirectional_coverage_pct'],x['group_id']].add(x['Protein_ID'])
    gdict=defaultdict(list)
    for r in loc: gdict[r['Protein_ID']].append(r)
    taxonomy=[]
    for (identity,coverage,gid),proteins in sorted(grouped.items()):
        mapped=[r for key in proteins for r in gdict[key]]
        scopes=defaultdict(list)
        for r in mapped:
            for key in [('cohort','all'),('species',r['Species_current']),('genus',r['Genus'])]: scopes[key].append(r)
            cohort='L_plantarum' if r['Species_current']=='Lactiplantibacillus plantarum' else 'other'
            scopes['cohort',cohort].append(r)
        for (rank,taxon),v in sorted(scopes.items()):
            taxonomy.append(dict(identity_pct=identity,min_bidirectional_coverage_pct=coverage,group_id=gid,rank=rank,scope=taxon,
                genomes_total=len(subsets[rank,taxon]),unique_sequences=len({r['Protein_ID'] for r in v}),loci=len(v),
                genomes=len({r['Genome_ID'] for r in v})))
    write(out/'cohort_taxon_statistics.tsv',stats,list(stats[0]))
    write(out/'taxon_sampling.tsv',overview,list(overview[0]))
    write(out/'copy_number_distribution.tsv',copy,list(copy[0]))
    write(out/'domain_distribution.tsv',by_arch_loc,['rank','scope','genomes_total','architecture','unique_sequences','loci','genomes'])
    write(out/'group_taxon_distribution.tsv',taxonomy,'identity_pct min_bidirectional_coverage_pct group_id rank scope genomes_total unique_sequences loci genomes'.split())
    return dict(genomes=len(calls),candidate_loci=len(loc),marker_locus_associations=len(loc),unique_sequences=len(arch),
                strata=len(subsets),groups_across_thresholds=len(grouped))

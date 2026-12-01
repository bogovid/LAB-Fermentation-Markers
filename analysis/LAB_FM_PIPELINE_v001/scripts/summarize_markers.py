"""Count unique genome/locus keys separately from marker associations."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from io_tools import tsv,write
from pipeline import state

p=argparse.ArgumentParser()
p.add_argument('--results',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
p.add_argument('--marker',action='append',required=True)
args=p.parse_args()
if len(args.marker)!=len(set(args.marker)) or any(not x.isalnum() for x in args.marker): p.error('Unique marker IDs required')
members=defaultdict(set)
gc_count=0
for marker in args.marker:
    module=args.results/marker/'P01'
    data=state(module)
    for row in tsv(module/'loci.tsv'):
        members[row['Genome_ID'],row['locus_tag']].add(marker)
        gc_count+=len(row['GC_ids'].split(';'))
metrics={'markers':len(args.marker),'distinct_genome_locus_pairs':len(members),
         'marker_locus_associations':sum(map(len,members.values())),
         'GC_locus_associations':gc_count,'loci_shared_by_markers':sum(len(x)>1 for x in members.values())}
write(args.output,[metrics],list(metrics))

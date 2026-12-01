import csv,re,sys
from collections import defaultdict
from pathlib import Path
root=Path(__file__).resolve().parents[1]
cfg=list(csv.DictReader(open(root/'config/title_queries.tsv'),delimiter='\t'))
source=list(csv.reader(open(sys.argv[1]),delimiter='\t'))
tax=['Lactiplantibacillus','Lactococcus','Levilactobacillus','Lactobacillus','Pediococcus','Leuconostoc','Weissella','Bifidobacterium',
     'Bacillus subtilis','Brevibacillus','Escherichia coli K-12','Escherichia coli str. K-12','Corynebacterium glutamicum',
     'Saccharomyces cerevisiae','Methanosarcina','Enterococcus faecalis V583','Geobacillus','Clostridium acetobutylicum']
for c in cfg:
    for role,key in [('positive','positive_RE'),('different','differential_RE')]:
        pattern=re.compile(c[key],re.I)
        chosen=defaultdict(list)
        for row in source:
            rec=row[1].removeprefix('RecName: Full=').split(';')[0]
            if not pattern.search(rec):continue
            for i,t in enumerate(tax):
                if '['+t.lower() in row[1].lower():
                    chosen[i].append(row)
                    break
        print(c['marker'],role)
        for i, rows in sorted(chosen.items()):
            for r in rows[:2]: print('  ',r[0],r[1].split(';')[0],r[1].rsplit('[',1)[-1],r[-1])

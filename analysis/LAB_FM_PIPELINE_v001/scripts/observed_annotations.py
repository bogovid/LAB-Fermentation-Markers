"""Describe annotated alternatives in existing hits, without editing the original rules."""
from collections import Counter
import json
from pathlib import Path
from io_tools import tsv,write
root=Path(__file__).resolve().parents[1]
config=json.loads((root/'MARKER_CONFIG.json').read_text())
m={entry['Gene_ID']:key for key,record in config['markers'].items() for entry in record['entries']}
fields=['marker_id','GC_id','observed_Prokka_gene','observed_Prokka_EC','observed_Prokka_product','original_evidence','historical_rows']
counts=Counter((m[r['Gene_ID']],r['Gene_ID'],r['Prokka_gene'],r['EC_number'],r['product'],r['Evidence'])
               for r in tsv(config['original_hits']) if r['Gene_ID'] in m)
write(root/'config/observed_annotations.tsv',(dict(zip(fields,(*key,value))) for key,value in sorted(counts.items())),fields)

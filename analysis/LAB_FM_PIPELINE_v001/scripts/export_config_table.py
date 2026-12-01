import json
from pathlib import Path
from io_tools import write
root=Path(__file__).resolve().parents[1]
config=json.loads((root/'MARKER_CONFIG.json').read_text())
rows=[]
for key,m in config['markers'].items():
    defn=m['definition']
    t=m['thresholds']
    rows.append(dict(marker_id=key,gene_symbol=defn['Gene_symbol'],GC_ids=defn['Gene_IDs'],
                     FM_ids=defn['Module_IDs'],enzyme=defn['Enzyme_name'],original_EC=defn['EC_numbers'],
                     KEGG_KO=defn['KEGG_KOs'],detection_rule=m['rule'],
                     alternate_source='config/observed_annotations.tsv',
                     validated_panel=(m.get('reference_panel') or {}).get('fasta',''),
                     expected_architecture=';'.join('/'.join(r['ordered']) for r in m.get('architectures',[])),
                     grouping_identity_coverage=';'.join(f'{identity}/{coverage}' for identity,coverage in t['group_identity_coverage']),
                     screening_evalue=t['report_evalue'],grouping_evalue=t['grouping_evalue'],
                     machine_config=f'MARKER_CONFIG.json#/markers/{key}'))
write(root/'MARKER_CONFIG.tsv',rows,list(rows[0]))

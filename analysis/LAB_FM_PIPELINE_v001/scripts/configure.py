"""Snapshot the operational catalogue and cohort into the new pipeline."""
import os
import csv, json, shutil
from pathlib import Path

root = Path(os.environ["ANALYSIS_ROOT"])
audit = root/'LAB_FERMENTATION_MARKERS_AUDIT_v001'
source = Path(os.environ["INPUT_ROOT"])
target = Path(__file__).resolve().parents[1]
with (audit/'MARKER_DEFINITIONS.tsv').open() as stream:
    definitions = list(csv.DictReader(stream, delimiter='\t'))
with (source/'metadata/processed/gene_catalog_analysis_ready.csv').open() as stream:
    catalog = {r['Gene_ID']:r for r in csv.DictReader(stream)}
markers = {}
for row in definitions:
    ids = row['Gene_IDs'].split(';')
    entries = [catalog[key] for key in ids]
    markers[row['Marker_ID']] = dict(definition=row, entries=entries, alternative_annotation_names=[], rule='gene_OR_EC',
        reference_panel=None, architectures=[], thresholds={'report_evalue':.001,'grouping_evalue':1e-5,
        'group_identity_coverage':[[30,60],[50,70],[80,80],[95,90]],'partial_length_fraction':.65,
        'alternative_architecture_min_sequences':2, 'divergent_identity_coverage':[30,60],
        'divergent_max_group_sequences':2})
assert len(markers)==28 and len(catalog)==31
assert sorted(x['Gene_ID'] for m in markers.values() for x in m['entries'])==sorted(catalog)
adh = root/'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001'
classification = root/'LAB_FM_M01_ADHE_SEQUENCE_CLASSIFICATION_v001'
markers['UM021']['reference_panel'] = dict(fasta=str(adh/'ADHE_EXPANDED_REFERENCE_PANEL.faa'),
    metadata=str(adh/'ADHE_EXPANDED_REFERENCE_METADATA.tsv'), package=str(adh))
markers['UM021']['verified_pfam'] = dict(table=str(classification/'ADHE_PFAM_RAW.tsv'), package=str(classification),
    fasta=str(root/'LAB_FM_M01_ADHE_SEQUENCE_INVENTORY_v001/ADHE_UNIQUE_PROTEINS.faa'),
    version='38.2', options='--cut_ga',
    database_sha256='4b0da6399b97d2b23329de82190b2e5705bde1dea4cb2d028a52712d5966739e')
markers['UM021']['architectures'] = [dict(label='ALDH_then_Fe_ADH', ordered=['PF00171','PF00465','PF25137'])]
config = dict(schema_version=1, cohort='config/cohort.tsv', expected_genomes=507, expected_plantarum=411,
    prokka_root=str(source/'analysis/prokka_annotations'), original_matrix=str(source/'analysis/functional_modules/fermentation/fermentation_gene_matrix.csv'),
    original_hits=str(source/'analysis/functional_modules/fermentation/fermentation_marker_hits.tsv'),
    pfam=dict(path=str(root/'LAB_Genome_Platform/databases/pfam/Pfam-A.hmm'),version='38.2',
              sha256=markers['UM021']['verified_pfam']['database_sha256']),
    execution_gate_marker='UM021', markers=markers,
    validated_packages=[str(root/name) for name in ('LAB_FERMENTATION_MARKERS_AUDIT_v001',
        'LAB_FM_M01_ADHE_SEQUENCE_INVENTORY_v001','LAB_FM_M01_ADHE_SEQUENCE_CLASSIFICATION_v001',
        'LAB_FM_M01_ADHE_FAMILY_RESOLUTION_v001')])
(target/'MARKER_CONFIG.json').write_text(json.dumps(config,indent=2,ensure_ascii=False)+'\n')
shutil.copyfile(audit/'DATA_INVENTORY.tsv',target/'config/cohort.tsv')
shutil.copyfile(source/'metadata/processed/gene_catalog_analysis_ready.csv',target/'config/original_catalog.csv')

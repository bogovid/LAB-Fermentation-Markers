from select_panel import OUT, P, fasta, rows, sha

REQUIRED = (
    'README.md','P07_CANDIDATE_SELECTION.tsv','P07_EXISTING_STRUCTURE_AUDIT.tsv',
    'P07_REFERENCE_STRUCTURES.tsv','P07_FUNCTIONAL_RESIDUES_QUALIFIED.tsv',
    'P07_FUNCTIONAL_RESIDUES_UNRESOLVED.tsv','P07_STRUCTURAL_COMPARISON_MATRIX.tsv',
    'P07_MINIMAL_PANEL.faa','P07_NEW_PREDICTIONS.faa','P07_ALTERNATIVE_CANDIDATES.tsv',
    'P07_SELECTION_RATIONALE.md','P07_PREPARATION_QC.md',
)
for file in REQUIRED:
    assert (OUT/file).is_file(), file
panel = rows(OUT/'P07_CANDIDATE_SELECTION.tsv')
full = fasta(OUT/'P07_MINIMAL_PANEL.faa')
pending = fasta(OUT/'P07_NEW_PREDICTIONS.faa')
assert len(panel)==len(full)==10 and pending.items() <= full.items()
assert len(pending)<=10
assert len(list((OUT/'P07_INDIVIDUAL_FASTA').glob('*.faa')))==10
external = rows(OUT/'P07_EXISTING_STRUCTURE_AUDIT.tsv')
refs = rows(OUT/'P07_REFERENCE_STRUCTURES.tsv')
comparison = rows(OUT/'P07_STRUCTURAL_COMPARISON_MATRIX.tsv')
for c in panel:
    cid = c['candidate_id']
    sequence = full[cid]
    assert fasta(OUT/'P07_INDIVIDUAL_FASTA'/f'{cid}.faa') == {cid: sequence}
    assert len(sequence)==int(c['length']) and sha(sequence)==c['sha256']
    assert set(sequence)<=set('ACDEFGHIKLMNPQRSTVWY')
    audit = [r for r in external if r['candidate_id']==cid]
    assert {r['database'] for r in audit}=={'PDB','AlphaFold DB'}
    assert any(r['candidate_a']==cid or r['comparator_b']==cid for r in comparison)
for row in comparison:
    assert row['candidate_a'] in full
    assert row['comparator_b'] in full or row['comparator_b'].split(':')[0] in {r['pdb'] for r in refs}
qualified = rows(OUT/'P07_FUNCTIONAL_RESIDUES_QUALIFIED.tsv')
unresolved = rows(OUT/'P07_FUNCTIONAL_RESIDUES_UNRESOLVED.tsv')
assert sum(r['status']=='RETAINED_P06' for r in qualified)==8
assert len(rows(P/'FUNCTIONAL_RESIDUE_REGISTER.tsv'))==17
assert len(qualified)==20 and len(unresolved)==7
print(f'PASS {len(panel)} sequences, {len(pending)} conditional prediction entries, '
      f'{len(comparison)} comparisons, {len(qualified)} qualified residues, '
      f'{len(unresolved)} unresolved/partial register records')

# Integrity and reproducibility scope

Original source manifests are retained as provenance
records. They may refer to files not included in this
selective release.

SOURCE_MANIFEST_AUDIT.tsv documents these differences.

The root SHA256SUMS.txt is the authoritative manifest
for the distributed package.

Six scripts were adapted to parameterize local paths.
Original and adapted hashes are recorded in
CODE_ADAPTATION_MANIFEST.tsv.

Syntax validation does not establish complete runtime
or end-to-end reproducibility.

The original annotated genome inputs are distributed
in a separate verified archive covering 507 assemblies
and FAA, FFN, FNA and GFF files.

GBK files and original unannotated FASTA files are not
included in that archive.

## KEGG redistribution restrictions

Following publication permission Ref. 263643
and clarification from Kanehisa Laboratories
dated 1 December 2026, original KEGG-derived
reference sequences are excluded from the
public release candidates.

The restriction concerns 14 reference-panel
memberships representing nine unique protein
sequences.

Accession identifiers, sequence hashes and
permitted derived analytical results are retained.

Twenty-three sanitized sequence alignments
are publication derivatives, not the original
inputs used for phylogenetic inference.

Original analytical inputs and scientific
outputs remain preserved in the local
research environment.

Reference reconstruction instructions are
provided in documentation/KEGG_reconstruction/.

Independent end-to-end reproducibility
has not been validated.

# KEGG and the publication files

Kanehisa Laboratories granted manuscript publication permission Ref. 263643
on 30 November 2026. On 1 December 2026, Kanehisa Laboratories requested
publication of accession identifiers and derived analytical results with
the original KEGG protein sequences excluded from the public archive.

`KEGG_REFERENCE_MEMBERSHIPS.tsv` records 14 marker-panel memberships
representing nine unique protein sequences. Sequence SHA-256 values were
calculated over uppercase, ungapped amino-acid strings with whitespace and
terminal stop markers omitted. The frozen inventory records the retrieval
source separately from accession cross-references.

`KEGG_PUBLICATION_CHANGES.tsv` maps the frozen paths to the publication
paths and records the corresponding checksums. Files named
`*.publication-derivative.faa` are row-filtered publication alignments with
the original columns. Phylogenetic inference used the full frozen
alignments, and trees and results describe those analyses. A tree may
contain tips whose sequence rows are omitted from the publication copy.
HMMER alignment sections for affected reference queries were omitted
while the query identifiers, domain scores, coordinates and statistics
were retained.

Identical amino-acid strings can occur in independently sourced material.
The retained cohort copies trace to Prokka predictions from documented
RefSeq assemblies. Independently sourced Swiss-Prot, AlphaFold DB and
wwPDB records retain their source attribution and terms. Deduplicated
reference records without separable provenance were excluded even when
a separately sourced copy of the same amino-acid string exists.

Frozen analytical manifests and historical checksums describe the original
inputs and outputs. Affected historical checksum files use the name
`FROZEN_SOURCE_SHA256SUMS.txt`. The root `SHA256SUMS.txt` records the
files in this publication copy.

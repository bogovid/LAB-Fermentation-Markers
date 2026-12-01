# Reconstructing the KEGG reference-panel memberships

## Publication permission

Kanehisa Laboratories granted publication permission Ref. 263643 on
30 November 2026 for results from KEGG use in the Indian Journal of
Microbiology manuscript. On 1 December 2026, Kanehisa Laboratories
clarified that the author may publish accession identifiers and derived
analytical results with the original KEGG sequences excluded from the
public archive.

The accompanying [accession manifest](KEGG_PUBLIC_ACCESSION_MANIFEST.tsv)
lists 14 memberships spanning nine unique protein sequences. Each row
records the original reference and panel record identifiers, marker,
KEGG accession, frozen length and sequence SHA-256, and retrieval source.

## Retrieve and verify a private copy

1. Confirm that your use is authorized under the terms that apply to you.
   Open the KEGG entry URL in the row’s retrieval provenance and obtain
   the protein amino-acid sequence for that accession through an access
   route permitted by KEGG. Save the record in a private working directory
   and record the accession, URL, and retrieval date. [KEGG terms](https://www.kegg.jp/kegg/legal.html)
2. Remove the FASTA header, whitespace, alignment gaps (`-` and `.`) and
   the terminal stop marker (`*`), if present. Convert the residue letters
   to uppercase. Count the residues and calculate SHA-256 over the ASCII
   residue string alone, with no final newline. Compare both values to the
   manifest. A mismatch means the retrieved sequence is unverified
   against the frozen panel. Resolve it with the data provider or an
   authorized frozen copy before using it for historical reconstruction.
3. Retrieve each unique accession once. For every manifest row, place
   the verified sequence in the corresponding marker panel under
   `original_panel_record_id` where the frozen file uses the
   marker-qualified identifier, or under `original_reference_id` where
   the inventory records the older unqualified header. Keep each marker
   membership even when multiple rows share a sequence hash. For a
   hash-keyed reference cache, use one record per sequence digest.
   Preserve the other source records in the working files and keep
   retrieved sequences out of the public copies.

## Files and analytical inputs

The package-specific `documentation/KEGG_PUBLICATION_CHANGES.tsv`
maps each affected frozen path to its publication path and records the
action and file hashes. It is one directory above this guide in the
publication candidates. At the Task C working-directory level,
`PUBLICATION_CHANGES.tsv` covers both packages and
`FROZEN_BLAST_INSPECTION.tsv` describes the earlier BLAST exclusions.

In Zenodo’s `analysis/LAB_FM_PIPELINE_P05_v001/panels/`, the omitted
`UM027.faa` and `UM028.faa` need to be recreated for workflows that
require those original panels. Both use the same protein and have
separate marker memberships. Use the inventories to identify the
affected records in other reference panels, combined FASTA files,
and caches. Where an older file uses a retrieval alias or a digest
as its header, follow that file’s frozen provenance and identifier
scheme. The excluded Git object database is repository history.
Frozen BLAST database components belong to the original workflow
and are outside the release candidates.

The 23 files named `*.publication-derivative.faa` contain selected
rows from the original alignments with their original columns.
Phylogenetic inference used the full frozen alignments. A retrieved
ungapped sequence and matching digest can restore a panel membership,
but reproducing the original gapped rows and exact file bytes requires
the authorized frozen inputs or the original workflow, software,
settings, and input order. The same distinction applies to raw HMMER
alignment reports and BLAST databases. Published trees and numerical
results derive from the frozen analysis.

Independent end-to-end reproducibility has not been validated.
The procedure above documents sequence identity and panel membership.

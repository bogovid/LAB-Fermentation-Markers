from collections import Counter, defaultdict
from common import *

metadata = list(tsv(ROOT / 'ALL28_REFERENCE_METADATA.tsv'))
by_marker = defaultdict(dict)
for row in metadata:
    members = by_marker[row['marker_id']]
    require(row['blast_id'] not in members, row['blast_id'])
    members[row['blast_id']] = row
require(len(by_marker) == 28, 'panel count')

sequence_hashes = set()
for marker, members in by_marker.items():
    seqs = fasta_index(ROOT / 'panels' / f'{marker}.faa')
    require(set(seqs) == set(members), marker)
    require({'positive', 'differential'} <= {r['role'] for r in members.values()}, marker)
    for key, seq in seqs.items():
        row = members[key]
        require(digest(seq) == row['sequence_sha256'], key)
        require(len(seq) == int(row['sequence_length']), key)
        sequence_hashes.add(digest(seq))

blast = list(tsv(ROOT / 'ALL28_REFERENCE_BLASTP.tsv'))
self_hits = set()
for row in blast:
    members = by_marker[row['marker_id']]
    q, s = row['query'], row['subject']
    require(q in members and s in members, (q, s))
    if q == s and float(row['identity_pct']) == 100:
        self_hits.add(q)
require(len(self_hits) == len(metadata), 'BLAST self hit missing')

pfam = list(tsv(ROOT / 'ALL28_REFERENCE_PFAM.tsv'))
require({r['protein'] for r in pfam} == sequence_hashes, 'GA hashes')
readiness = list(tsv(ROOT / 'ALL28_SEARCH_READINESS.tsv'))
require({r['marker_id'] for r in readiness} == set(by_marker), 'readiness coverage')
print(f'PASS: {len(by_marker)} panels, {len(metadata)} records and self hits, {len(sequence_hashes)} AA SHA256 with GA domains')
print(Counter(r['status'] for r in readiness))

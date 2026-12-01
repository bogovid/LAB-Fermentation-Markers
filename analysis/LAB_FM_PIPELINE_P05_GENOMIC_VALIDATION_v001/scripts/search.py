from common import *
COLS='qseqid sseqid pident length qlen slen qstart qend sstart send sframe evalue bitscore'.split()
def main():
    for r in rows(ROOT/'GENOMIC_VALIDATION_TARGETS.tsv'):
        m,g=r['marker_id'],r['Genome_ID']
        d=ROOT/'raw'/f'{m}_{g}'
        d.mkdir(exist_ok=True)
        done=d/'_SUCCESS.json'
        if complete(done):
            continue
        subject=Path(r['fna'])
        assert sha(subject)==r['fna_sha256']
        query=CAL/'panels'/f'{m}.faa'
        lengths={h.split()[0]:len(s) for h,s in fasta(subject)}
        assert sum(1 for _ in fasta(subject))==len(lengths) and lengths
        out=d/'tblastn.tsv'
        logcmd(['tblastn','-query',str(query),'-subject',str(subject),'-db_gencode','11','-seg','yes',
            '-comp_based_stats','2','-evalue','0.01','-max_target_seqs',str(max(len(lengths),500)),
            '-outfmt','6 '+' '.join(COLS)],out,d/'tblastn.log')
        for hit in hits(out):
            assert int(hit['slen'])==lengths[hit['sseqid']]
            assert 1<=int(hit['sstart'])<=int(hit['slen']) and 1<=int(hit['send'])<=int(hit['slen'])
        checkpoint(done,[out,d/'tblastn.log'])
def hits(path):
    with path.open() as f:
        for line in f:
            yield dict(zip(COLS,line.rstrip('\n').split('\t'),strict=True))
if __name__=='__main__': main()

import csv, subprocess, tempfile, shlex
from itertools import groupby
from common import *
headers='marker_id query subject identity_pct alignment_length query_length subject_length qstart qend sstart send evalue bitscore q_HSP_coverage s_HSP_coverage'.split()
with (ROOT/'ALL28_REFERENCE_BLASTP.tsv').open('w') as out,(ROOT/'logs/reference_blast_commands.log').open('w') as log,tempfile.TemporaryDirectory() as tmp:
    w=csv.writer(out,delimiter='\t',lineterminator='\n')
    w.writerow(headers)
    for fa in sorted((ROOT/'panels').glob('*.faa')):
        seqs=fasta_index(fa)
        db=Path(tmp)/fa.stem
        opts=['makeblastdb','-in',str(fa),'-dbtype','prot','-out',str(db)]
        log.write(shlex.join(opts)+'\n'); log.flush()
        subprocess.run(opts,check=True,stdout=log,stderr=subprocess.STDOUT)
        opts=['blastp','-query',str(fa),'-db',str(db),'-seg','yes','-comp_based_stats','2','-evalue','0.001',
              '-num_threads','4','-max_target_seqs','1000','-outfmt','6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore']
        log.write(shlex.join(opts)+'\n'); log.flush()
        result=subprocess.run(opts,check=True,capture_output=True,text=True)
        log.write(result.stderr)
        count=0
        for row in csv.reader(result.stdout.splitlines(),delimiter='\t'):
            q,s=row[:2]
            ql,sl,qs,qe,ss,se=map(int,row[4:10])
            require(1<=qs<=qe<=ql==len(seqs[q]) and 1<=ss<=se<=sl==len(seqs[s]),'BLAST invalid coordinates')
            count+=1
            w.writerow([fa.stem]+row+[f'{(qe-qs+1)/ql:.6f}',f'{(se-ss+1)/sl:.6f}'])
        print(fa.stem,len(seqs),count)

import csv
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from io_tools import write,tsv,sha
from prioritize import CODE
from inventory import norm,ecset
from screen import unionlen,groups

class Fixture(unittest.TestCase):
    def test_normalization(self):
        self.assertEqual(norm(' aDhE_4 '),'adhe')
        self.assertEqual(norm('adhE_4_extra'),'adhe_4_extra')
        self.assertEqual(ecset('1.1.1.1/ 2.1.2.1;1.1.1.1'),{'1.1.1.1','2.1.2.1'})
        self.assertEqual(unionlen([(2,4),(1,5),(7,8),(8,9)]),8)

    def test_clustering_requires_reciprocal_support_and_keeps_singletons(self):
        with tempfile.TemporaryDirectory() as raw:
            f=Path(raw)/'test.tsv'
            fields='query subject identity_pct qstart qend sstart send query_length subject_length evalue'.split()
            data=[('a','b',80),('b','a',90),('b','c',100)]
            rows=[dict(zip(fields,[a,b,i,1,80,1,80,100,100,1e-30])) for a,b,i in data]
            write(f,rows,fields)
            result=list(groups(f,['a','b','c'],[(80,80)],1e-5))
            self.assertEqual({r['Protein_ID']:r['group_sequences'] for r in result},{'a':2,'b':2,'c':1})

    @unittest.skipUnless(all(shutil.which(k) for k in ('blastp','makeblastdb','hmmscan','hmmpress')),
                         'BLAST+ and HMMER required for the integration fixture')
    def test_integration(self):
        with tempfile.TemporaryDirectory() as raw:
            work=Path(raw)
            self.exercise(work)

    def exercise(self,work):
        # The three assemblies, annotations, translations and matrix below are synthetic.
        rng=random.Random(1503)
        protein='M'+''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(159))
        second=protein[:50]+('N' if protein[50]!='N' else 'D')+protein[51:]
        meta='Genome_ID Accession Species_current Genus Study_group'.split()
        samples=[dict(zip(meta,['LABG_00'+str(n),'TEST_'+str(n),
            'Lactiplantibacillus plantarum' if n==1 else 'Synthetic species','Test','fixture']))
            for n in (1,2,3)]
        write(work/'cohort.tsv',samples,meta)
        marker_ids={'T01':[('G1','one','1.1.1.1'),('G2','one','1.1.1.1')],
                    'T02':[('G3','two','1.1.1.1')],'T03':[('G4','three','3.3.3.3')]}
        replacement={'T01':[], 'T02':['not_part_of_original_rule'],'T03':[]}
        markers={}
        for identifier,entries in marker_ids.items():
            markers[identifier]={'definition':{'Marker_ID':identifier,'Gene_IDs':';'.join(e[0] for e in entries)},
                'entries':[dict(Gene_ID=gc,Gene_symbol=gene,EC_number=ec) for gc,gene,ec in entries],
                'rule':'gene_OR_EC','alternative_annotation_names':replacement[identifier],'architectures':[],
                'thresholds':{'report_evalue':1e-3,'grouping_evalue':1e-5,'group_identity_coverage':[[30,60],[95,90]],
                              'divergent_identity_coverage':[30,60],'divergent_max_group_sequences':2,
                              'partial_length_fraction':.65,'alternative_architecture_min_sequences':2}}
        annotation=['locus_tag','ftype','length_bp','gene','EC_number','COG','product']
        cases=[
            [('L1','one_1','',protein),('L2','other','1.1.1.1',second)],
            [('L1','one','1.1.1.1',protein)],
            [('L1','not_part_of_original_rule','',second)],
        ]
        matrices=[['1','1','1','0'],['1','1','1','0'],['0','0','0','0']]
        matches=[
            [('L1','one_1','','gene',['G1','G2']),('L2','other','1.1.1.1','EC',['G1','G2','G3'])],
            [('L1','one','1.1.1.1','gene+EC',['G1','G2']),('L1','one','1.1.1.1','EC',['G3'])],
            []]
        hits=[]
        for n,sample in enumerate(samples):
            gid=sample['Genome_ID']
            folder=work/gid
            folder.mkdir()
            rows=[dict(zip(annotation,[tag,'CDS',3*(len(seq)+1),gene,ec,'','fixture'])) for tag,gene,ec,seq in cases[n]]
            write(folder/(gid+'.tsv'),rows,annotation)
            for suffix in ('faa','ffn'):
                with (folder/(gid+'.'+suffix)).open('w') as f:
                    for tag,gene,ec,seq in cases[n]:
                        cds='ATG'+''.join([k for k,v in CODE.items() if v==aa][n%len([k for k,v in CODE.items() if v==aa])]
                                           for aa in seq[1:])+'TAA'
                        f.write(f'>{tag} fixture 5->3\n'+(seq if suffix=='faa' else cds)+'\n')
            for tag,gene,ec,evidence,refs in matches[n]:
                for gc in refs: hits.append(dict(Genome_ID=gid,Gene_ID=gc,locus_tag=tag,Prokka_gene=gene,EC_number=ec,product='fixture',Evidence=evidence))
        write(work/'hits.tsv',hits,list(hits[0]))
        with (work/'matrix.csv').open('w') as f:
            writer=csv.writer(f)
            writer.writerow(['Genome_ID','G1','G2','G3','G4'])
            writer.writerows([sample['Genome_ID'],*values] for sample,values in zip(samples,matrices))
        db=work/'fixture.hmm'
        source=Path(os.environ["PF00389_HMM"])
        if not source.is_file(): self.skipTest('Local GA fixture HMM unavailable')
        shutil.copyfile(source,db)
        subprocess.run(['hmmpress',str(db)],capture_output=True,check=True)
        cfg=dict(schema_version=1,cohort='cohort.tsv',expected_genomes=3,expected_plantarum=1,prokka_root='.',
                 original_matrix='matrix.csv',original_hits='hits.tsv',execution_gate_marker='T01',
                 markers=markers,pfam={'path':str(db),'version':'fixture_GA','sha256':sha(db)})
        conf=work/'config.json'
        conf.write_text(json.dumps(cfg))
        results=work/'results'
        cmd=[sys.executable,str(ROOT/'scripts/pipeline.py')]
        tail=['--config',str(conf),'--results',str(results),'--logs',str(work/'logs'),'--threads','1']
        def run(args, passed=True):
            x=subprocess.run(cmd+args+tail,capture_output=True,text=True)
            self.assertEqual(x.returncode==0,passed,x.stdout+x.stderr)
            return x
        self.assertIn('Execution gate',run(['P01','--marker','T02'],False).stderr)
        self.assertIn('Missing completed module',run(['P03','--marker','T01'],False).stderr)
        run(['all','--marker','all','--approve-expanded-cohort'])
        self.assertIn('verified checkpoint',run(['all','--marker','T01']).stdout)
        calls=list(tsv(results/'T01/P01/genome_calls.tsv'))
        self.assertEqual([x['original_call'] for x in calls],['1','1','0'])
        self.assertEqual([x['disjoint_nonempty'] for x in calls],['1','0','0'])
        self.assertEqual([x['gene_plus_EC'] for x in calls],['0','1','0'])
        self.assertEqual(len(list(tsv(results/'T01/P01/catalog_calls.tsv'))),6)
        self.assertEqual(len(list(tsv(results/'T01/P02/architectures.tsv'))),2)
        pm=json.loads((results/'T01/P02/_SUCCESS.json').read_text())['metrics']
        self.assertEqual(pm['Pfam_mode'],'fresh_hmmscan')
        self.assertEqual(pm['no_GA_hit'],2)
        self.assertEqual(len(list(tsv(results/'T03/P02/architectures.tsv'))),0)
        records=list(tsv(results/'T01/P04/CDS_locus_map.tsv'))
        self.assertEqual(sum(x['different_CDS_for_same_protein']=='1' for x in records),2)
        self.assertTrue(all(x['translation_matches_FAA']=='1' for x in records))
        summary=work/'cross.tsv'
        subprocess.run([sys.executable,str(ROOT/'scripts/summarize_markers.py'),'--results',str(results),
                        '--output',str(summary),'--marker','T01','--marker','T02'],check=True)
        data=next(tsv(summary))
        self.assertEqual((data['distinct_genome_locus_pairs'],data['marker_locus_associations'],data['GC_locus_associations']),('3','5','8'))
        with (results/'T01/P02/architectures.tsv').open('a') as f: f.write('changed\n')
        self.assertIn('Output checksum mismatch',run(['P03','--marker','T01'],False).stderr)

if __name__=='__main__':
    unittest.main()

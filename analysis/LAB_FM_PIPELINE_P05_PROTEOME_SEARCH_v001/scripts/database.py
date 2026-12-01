import re
from common import *

def main():
    d=ROOT/'db'
    done=d/'_SUCCESS.json'
    if complete(done):
        return
    for r in rows(CAL/'FROZEN_REFERENCE_MANIFEST.tsv'):
        assert sha(CAL/r['path'])==r['sha256'],r['path']
    cohort=list(rows(BASE/'config/cohort.tsv'))
    assert len({g['Genome_ID'] for g in cohort})==len(cohort)==507
    assert sum(g['Species_current']=='Lactiplantibacillus plantarum' for g in cohort)==411
    cache={r['Genome_ID']:r for r in rows(PROD/'config/prokka_cache_manifest.tsv') if r['format']=='faa'}
    assert set(cache)=={g['Genome_ID'] for g in cohort}
    seen=set()
    membership=[]
    manifest=[]
    unique={}
    whole=d/'proteomes.faa'
    with whole.open('w') as out:
        for genome in cohort:
            gid=genome['Genome_ID']
            r=cache[gid]
            p=Path(r['cache'])
            assert sha(p)==r['sha256'] and r['source']==genome['faa_WSL_path']
            assert p.stat().st_size==int(r['bytes'])==int(genome['faa_bytes'])
            count=res=ambiguous=0
            for header,aa in fasta(p):
                locus=header.split()[0]
                protein=f'{gid}|{locus}'
                assert protein not in seen and re.fullmatch('[A-Z*]+',aa), (protein,aa)
                assert not '*' in aa.rstrip('*'),protein
                assert aa==aa.upper(),protein
                used=aa.rstrip('*')
                assert used,protein
                h=digest(used)
                seen.add(protein)
                unique.setdefault(h,used)
                out.write(f'>{protein}\n{aa}\n')
                count+=1
                res+=len(used)
                ambiguous+=len(set(used)-set('ACDEFGHIKLMNPQRSTVWY'))>0
                membership.append(dict(Protein_ID=protein,Genome_ID=gid,locus_tag=locus,Protein_SHA256=h,
                    length=len(used),terminal_stop=int(aa!=used)))
            assert count>0,gid
            manifest.append(dict(Genome_ID=gid,Accession=genome['Accession'],Species_current=genome['Species_current'],
                Genus=genome['Genus'],proteins=count,residues=res,ambiguous_proteins=ambiguous,
                original_FAA=r['source'],cache_FAA=str(p),FAA_SHA256=r['sha256']))
    pm=d/'protein_loci.tsv'
    tsv(pm,list(membership[0]),membership)
    mf=ROOT/'PROTEOME_DATABASE_MANIFEST.tsv'
    tsv(mf,list(manifest[0]),manifest)
    u=d/'unique.faa'
    write_fasta(u,unique.items())
    logcmd(['makeblastdb','-in',str(u),'-dbtype','prot','-out',str(d/'cohort')],None,ROOT/'logs/makeblastdb.log')
    info=d/'blastdb_info.txt'
    logcmd(['blastdbcmd','-db',str(d/'cohort'),'-info'],info,ROOT/'logs/blastdb_info.log')
    match=re.search(r'([\d,]+) sequences; ([\d,]+) total residues',info.read_text())
    assert match and [int(v.replace(',','')) for v in match.groups()]==[len(unique),sum(map(len,unique.values()))]
    summary=dict(assemblies=len(manifest),loci=len(seen),residues=sum(r['residues'] for r in manifest),
        unique=len(unique),unique_residues=sum(map(len,unique.values())),blast_bytes=sum(p.stat().st_size for p in d.glob('cohort.*')),
        ambiguous=sum(r['ambiguous_proteins'] for r in manifest),terminal_stop=sum(r['terminal_stop'] for r in membership))
    totals=d/'counts.json'
    totals.write_text(json.dumps(summary,indent=2)+'\n')
    checkpoint(done,[whole,u,pm,mf,info,totals,*sorted(d.glob('cohort.*'))])
    print(summary)

if __name__=='__main__':
    main()

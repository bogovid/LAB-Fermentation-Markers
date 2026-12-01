from collections import Counter
from common import *
from diversity import raw_fasta

def validate(infile,alignment,d,kind):
    original=raw_fasta(infile)
    aligned=raw_fasta(alignment)
    assert set(original)==set(aligned) and all(aligned[k].replace('-','')==s for k,s in original.items())
    widths={len(v) for v in aligned.values()}
    assert len(widths)==1 and min(widths)>0
    n=len(aligned)
    columns=list(zip(*aligned.values()))
    informative=0
    occupied=0
    for col in columns:
        c=Counter(a for a in col if a in 'ACDEFGHIKLMNPQRSTVWY')
        occupied+=sum(c.values())>=.70*n
        informative+=sum(v>=2 for v in c.values())>=2 and sum(c.values())>=.70*n
    kept=[i for i,col in enumerate(columns) if sum(a in 'ACDEFGHIKLMNPQRSTVWY' for a in col)>=.70*n]
    cleaned={tip:''.join(s[i] for i in kept) for tip,s in aligned.items()}
    clean_tips=sum(bool(s.strip('-X')) for s in cleaned.values())
    status='PASS' if n>=4 and clean_tips==n and occupied>=50 and informative>=10 else 'HOLD_LOW_INFORMATION'
    unique={}
    aliases=[]
    for tip,seq in sorted(cleaned.items()):
        if seq not in unique:
            unique[seq]=tip
        aliases.append(dict(alignment_tip=tip,tree_tip=unique[seq]))
    if len(unique)<4: status='HOLD_LOW_INFORMATION'
    if kind=='primary':
        tsv(d/'tree_tip_aliases.tsv',['alignment_tip','tree_tip'],aliases)
        if status=='PASS':
            write_fasta(d/'tree_input.faa',((tip,seq) for seq,tip in unique.items()))
    report=dict(rows=n,cols=len(columns),occupancy70_columns=occupied,informative_occupancy70=informative,
        clean_tips=clean_tips,distinct_masked_tips=len(unique),QC=status)
    (d/f'{kind}.qc.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

def sites(group,alignment,d):
    a=raw_fasta(alignment)
    refs={r['frozen_ref']:r['tip'] for r in rows(d/'reference_map.tsv')}
    mapped=[]
    counts=[]
    candidate={r['tip'] for r in rows(d/'locus_map.tsv')}
    for r in rows(ROOT/'FUNCTIONAL_RESIDUE_REGISTER.tsv'):
        if r['group']!=group or r['status']!='map': continue
        ref=refs[r['frozen_ref']]
        if ref not in a: continue
        target=int(r['position_1based'])
        col=[i for i,x in enumerate(a[ref]) if x!='-'][target-1]
        assert a[ref][col]==r['residue']
        c=Counter(a[k][col] for k in candidate if k in a)
        pos=dict(group=group,reference=r['frozen_ref'],reference_position=target,
                 alignment_column=col+1,reference_AA=r['residue'],site_type=r['site_type'])
        for tip in sorted(candidate & a.keys()):
            char=a[tip][col]
            mapped.append(pos|dict(tip=tip,observed_AA=char,ungapped_position=sum(x!='-' for x in a[tip][:col+1]) if char!='-' else '',
                status='gap' if char=='-' else 'unknown' if char not in 'ACDEFGHIKLMNPQRSTVWY' else 'conserved' if char==r['residue'] else 'variable'))
        seen={k for k in c if k in 'ACDEFGHIKLMNPQRSTVWY'}
        observed=sum(c[x] for x in seen)
        complete=observed==sum(c.values())
        state=('no_comparable_AA' if not seen else 'differences_observed' if seen!={r['residue']}
               else 'conserved' if complete else 'conserved_among_observed')
        counts.append(pos|dict(candidate_AA_tips=sum(c.values()),observed_valid_AA=observed,
            gaps=c['-'],residues=';'.join(f'{x}:{c[x]}' for x in sorted(c)),classification=state))
    header='group reference reference_position alignment_column reference_AA site_type'
    tsv(d/'residue_mapping.tsv',(header+' tip observed_AA ungapped_position status').split(),mapped)
    tsv(d/'residue_summary.tsv',(header+' candidate_AA_tips observed_valid_AA gaps residues classification').split(),counts)

def run(root,smoke):
    for d in sorted(root.iterdir()):
        if not d.is_dir(): continue
        assert complete(d/'_PREPARED.json')
        done=d/'_ALIGNMENT.json'
        if complete(done): continue
        outputs=[]
        for kind,src in [('review','all_review.faa'),('primary','primary_input.faa')]:
            fa=d/src
            n=len(raw_fasta(fa))
            if n==0: continue
            out=d/f'{kind}.aln.faa'
            if n==1:
                out.write_bytes(fa.read_bytes())
            else:
                options=['--localpair','--maxiterate','1000'] if n<=200 else ['--auto']
                logcmd(['mafft','--thread','4',*options,str(fa)],out,d/f'{kind}.mafft.log')
            report=validate(fa,out,d,kind)
            outputs.extend([out,d/f'{kind}.qc.json'])
            if kind=='primary': outputs.append(d/'tree_tip_aliases.tsv')
            if kind=='review': sites(d.name,out,d)
            print(d.name,kind,report,flush=True)
        outputs.extend(d/k for k in ('residue_mapping.tsv','residue_summary.tsv'))
        if (d/'tree_input.faa').exists():
            outputs.append(d/'tree_input.faa')
        checkpoint(done,[*outputs,ROOT/'FUNCTIONAL_RESIDUE_REGISTER.tsv'])

if __name__=='__main__':
    import sys
    smoke='--smoke' in sys.argv
    run(ROOT/'tests/families' if smoke else ROOT/'results/families',smoke)

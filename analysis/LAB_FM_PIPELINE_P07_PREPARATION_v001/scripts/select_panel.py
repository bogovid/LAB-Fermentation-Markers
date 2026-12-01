import csv
import hashlib
import subprocess
import textwrap
from pathlib import Path
from collections import Counter, defaultdict

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parent
P = ROOT / 'LAB_FM_PIPELINE_P06_v001'
I = ROOT / 'LAB_FM_PIPELINE_P06_INTERPRETATION_v001'
C = ROOT / 'LAB_FM_PIPELINE_P05_CALIBRATION_v001'
G = ROOT / 'LAB_FM_PIPELINE_P05_GENOMIC_VALIDATION_v001'
LP = 'Lactiplantibacillus plantarum'


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(path, records):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, list(records[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)


def fasta(path):
    return {block.splitlines()[0].split()[0]: ''.join(block.splitlines()[1:])
            for block in path.read_text().split('>')[1:]}


def sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def record(identifier, seq):
    return '>' + identifier + '\n' + textwrap.fill(seq, width=70) + '\n'


def main():
    for pkg in (I, P, C, G):
        subprocess.run(['sha256sum', '--quiet', '-c', 'SHA256SUMS.txt'], cwd=pkg, check=True)
        print(pkg.name, 'SHA256 PASS')
    variants = {r['Protein_ID']: r for r in rows(P/'SUPPORTED_LOCUS_VARIANT_MAP.tsv')
                if r['marker_id'] in {'UM028','UM008','UM026','UM021','UM005'}}
    refs = fasta(C/'ALL28_FINAL_REFERENCE_SEQUENCES.faa')
    placement = {r['frozen_ref']: r for r in rows(I/'REFERENCE_PLACEMENT.tsv')}
    edges = ('Npr_like.115','dPGM.034','Pox_PF02776.299','AdhE_fusion.062','TPI.041')
    sides = {r['side'][:-1]: {} for r in rows(I/'FOCUS_SPLITS.tsv') if r['edge'] in edges}
    for r in rows(I/'TREE_SPLIT_MEMBERSHIP.tsv'):
        if r['side'][:-1] in sides:
            sides[r['side'][:-1]][r['tree_tip']] = r['side'][-1]
    seq = {edge.split('.')[0]: fasta(P/'results/families'/edge.split('.')[0]/'all_review.faa') for edge in edges}
    npr = {r['tip']: r for r in rows(I/'RESIDUE_LOCAL_QC.tsv') if r['group']=='Npr_like'}
    candidates = defaultdict(list)
    for r in rows(I/'TREE_LOCUS_MAP.tsv'):
        if r['group'] not in seq or r['Species_current'] != LP:
            continue
        x = variants[r['Protein_ID']]
        assert x['Protein_SHA256'] == r['Protein_SHA256'] and x['Genome_ID'] == r['Genome_ID']
        assert x['cds_qc'] in {'exact','alternative_start'}
        aa = seq[r['group']][r['tip']]
        assert sha(aa) == r['Protein_SHA256']
        edge = next(e for e in edges if e.split('.')[0]==r['group'])
        side = sides[edge].get(r['ML_tip'], 'review_only')
        candidates[r['group']].append(r | dict(architecture=x['architecture'], cds_qc=x['cds_qc'],
                                               CDS_SHA256=x['CDS_SHA256'], split=edge, side=side, length=len(aa)))
    counts = {g: Counter(r['tip'] for r in ls) for g,ls in candidates.items()}
    modes = {g: Counter(r['length'] for r in ls if not r['tree_review']).most_common(1)[0][0]
             for g,ls in candidates.items()}

    def rank(r):
        return (bool(r['tree_review']), abs(r['length']-modes[r['group']]),
                -counts[r['group']][r['tip']], r['cds_qc']!='exact', r['Genome_ID'], r['Protein_ID'])

    def exact(r, reference):
        ref = refs[reference]
        assert sha(ref) == placement[reference]['tip'][1:]
        return seq[r['group']][r['tip']] == ref

    selected = {}
    alternatives = []

    def add(cid, pool, why, reference='', chosen=None):
        ordered = sorted(pool, key=lambda r: (not exact(r,reference) if reference else False, rank(r)))
        first = chosen or ordered[0]
        selected[cid] = first | dict(rationale=why)
        seen = {first['tip']}
        for r in ordered:
            if r['tip'] in seen:
                continue
            seen.add(r['tip'])
            alternatives.append((cid,r,why))
            if len(seen) == 4:
                break

    for cid, side, state in [('NPR_A_C42','A','C'),('NPR_B_C42','B','C'),('NPR_B_UNRESOLVED42','B','-')]:
        pool = [r for r in candidates['Npr_like'] if r['side']==side and npr[r['tip']]['observed_AA']==state]
        add(cid,pool,f'Side {side}; C42 aligned as {state}; prefer dominant-length and prevalent full AA')
    for group, prefix, a_ref, b_ref in [('dPGM','DPGM','UM008__Q88YY8.1','UM008__Q88T35.1'),
                                         ('Pox_PF02776','POX','','UM026__P37063')]:
        a = [r for r in candidates[group] if r['side']=='A']
        b = [r for r in candidates[group] if r['side']=='B']
        by_genome = defaultdict(list)
        for r in b:
            by_genome[r['Genome_ID']].append(r)
        pairs = [(x,y) for x in a for y in by_genome[x['Genome_ID']]
                 if x['Protein_ID'] != y['Protein_ID'] and (prefix!='POX' or x['architecture']==y['architecture'])]
        pairs.sort(key=lambda pair: (
            not exact(pair[0],a_ref) if a_ref else False,
            not exact(pair[1],b_ref), rank(pair[0]), rank(pair[1])))
        x,y = pairs[0]
        add(prefix+'_A',a,'Paired distinct loci in one assembly; '+('same ordered Pfam architecture' if prefix=='POX' else 'reference-aware pairing'),a_ref,x)
        add(prefix+'_B',b,'Paired distinct loci in one assembly; '+('same ordered Pfam architecture' if prefix=='POX' else 'reference-aware pairing'),b_ref,y)
    full = [r for r in candidates['AdhE_fusion'] if not r['tree_review']]
    add('ADHE_WCFS1',full,'Exact full-length frozen WCFS1 lp_3662 AA', 'UM021__WCFS1_lp_3662')
    assert exact(selected['ADHE_WCFS1'],'UM021__WCFS1_lp_3662')
    short = [r for r in candidates['AdhE_fusion'] if r['Genome_ID']=='LABG_0064' and r['length']==679]
    assert len(short)==1 and short[0]['tree_review']=='historical_fragment'
    assert any(r['Genome_ID']=='LABG_0064' and r['best_locus']==short[0]['original_locus']
               and r['FAA_sha256']==short[0]['Protein_SHA256'] and r['FFN_sha256']==short[0]['CDS_SHA256']
               and r['annotation_consistency']=='FNA_FFN_FAA_match'
               for r in rows(G/'GENOMIC_HIT_CLASSIFICATION.tsv'))
    add('ADHE_LABG0064',short,'P05 verified shorter E3 CDS; review-only, no ML placement')
    add('TPI_LP_MODAL',candidates['TPI'],'Most frequent full-length AA across L. plantarum')
    assert counts['TPI'][selected['TPI_LP_MODAL']['tip']] == max(counts['TPI'].values())
    assert len({r['tip'] for r in selected.values()})==len(selected)==10

    def info(cid,r, rationale):
        site = npr.get(r['tip'], {})
        return dict(candidate_id='P07_'+cid, group=r['group'], assembly=r['Genome_ID'],
                    assembly_accession=r['accession'], locus=r['original_locus'], protein_id=r['Protein_ID'],
                    species=r['Species_current'], length=r['length'], sha256=r['Protein_SHA256'],
                    split=r['split'] if r['side']!='review_only' else 'NA', side=r['side'],
                    ordered_Pfam=r['architecture'], CDS_QC=r['cds_qc'], CDS_sha256=r['CDS_SHA256'],
                    LP_loci_same_AA=counts[r['group']][r['tip']], C42_observation=site.get('observed_AA',''),
                    C42_window=site.get('candidate_window',''), C42_ungapped_coordinate=site.get('ungapped_position',''),
                    frozen_exact_references=';'.join(
                        ref for ref in placement if ref.startswith(variants[r['Protein_ID']]['marker_id']+'__')
                        and exact(r,ref)), rationale=rationale)

    panel = []
    for cid,r in selected.items():
        details = info(cid,r,r['rationale'])
        acc = details['candidate_id']
        entry = record(acc,seq[r['group']][r['tip']])
        (OUT/'P07_INDIVIDUAL_FASTA'/f'{acc}.faa').write_text(entry)
        panel.append(details)
    write(OUT/'P07_CANDIDATE_SELECTION.tsv',panel)
    (OUT/'P07_MINIMAL_PANEL.faa').write_text(''.join(
        (OUT/'P07_INDIVIDUAL_FASTA'/f"{r['candidate_id']}.faa").read_text() for r in panel))
    alt = []
    order = Counter()
    for cid,r,why in alternatives:
        order[cid]+=1
        alt.append(dict(replaces='P07_'+cid, rank=order[cid],
                        **info(cid+'_ALT'+str(order[cid]),r,why+'; single-slot fallback; recheck paired assembly and structure availability')))
    write(OUT/'P07_ALTERNATIVE_CANDIDATES.tsv',alt)
    print('PASS 10 distinct full deposited AA strings; all candidate hashes verified')


if __name__ == '__main__':
    main()

import csv
import hashlib
import json
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
P = BASE / 'LAB_FM_PIPELINE_P06_v001'
G = BASE / 'LAB_FM_PIPELINE_P05_GENOMIC_VALIDATION_v001'
C = BASE / 'LAB_FM_PIPELINE_P05_CALIBRATION_v001'
PROD = BASE / 'LAB_FM_PIPELINE_PRODUCTION_v001'
LP = 'Lactiplantibacillus plantarum'
AA = set('ACDEFGHIKLMNPQRSTVWY')


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(name, data, fields=None):
    with (OUT / (name + '.tsv')).open('w') as handle:
        writer = csv.DictWriter(handle, fields or list(data[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)


def fasta(path):
    result = {}
    for block in path.read_text().split('>')[1:]:
        h, *seq = block.splitlines()
        key = h.split()[0]
        assert key not in result
        result[key] = ''.join(seq)
    return result


def joined(values):
    return ';'.join(sorted(set(values)))


def stats(data):
    return dict(unique_AA=len({r['Protein_SHA256'] for r in data}),
                loci=len({r['Protein_ID'] for r in data}),
                assemblies=len({r['Genome_ID'] for r in data}),
                species=len({r['Species_current'] for r in data}),
                genera=len({r['Genus'] for r in data}),
                LP_loci=sum(r['Species_current'] == LP for r in data),
                LP_assemblies=len({r['Genome_ID'] for r in data if r['Species_current'] == LP}))


def partitions(path):
    # Parse the restricted IQ-TREE Newick syntax and retain the two sets of tips at each edge.
    tokens = iter(re.findall(r'[^(),:;\s]+|[(),:;]', path.read_text()))
    token = next(tokens)
    edges = []

    def consume():
        nonlocal token
        old = token
        token = next(tokens, None)
        return old

    def node():
        if token == '(':
            consume()
            tips = node()
            while token == ',':
                consume()
                tips |= node()
            assert consume() == ')'
        else:
            tips = {consume()}
        label = consume() if token not in {':', ',', ')', ';'} else ''
        if token == ':':
            consume()
            edges.append((tips.copy(), label, float(consume())))
        return tips

    tips = node()
    assert consume() == ';' and token is None
    assert len([s for s, _, _ in edges if len(s) == 1]) == len(tips)
    return tips, edges


def audit_inputs():
    records = []
    for directory in (P, G, C, PROD):
        for entry in (directory / 'SHA256SUMS.txt').read_text().splitlines():
            _, path = entry.split('  ', 1)
            assert (directory / path).is_file(), path
        subprocess.run(['sha256sum', '--quiet', '-c', 'SHA256SUMS.txt'], cwd=directory,
                                capture_output=True, text=True, check=True)
        records.append(dict(package=directory.name, files=len((directory / 'SHA256SUMS.txt').read_text().splitlines()),
                            status='PASS'))
    write('INPUT_INTEGRITY', records)


def main():
    audit_inputs()
    loci = rows(P / 'SUPPORTED_LOCUS_VARIANT_MAP.tsv')
    index = {(r['marker_id'], r['Protein_ID']): r for r in loci}
    progress = rows(PROD / 'PROGRESS.tsv')
    assert len(progress) == len({r['marker_id'] for r in progress}) == 28
    assert all(r['status'] == 'PASS' and r['completed_stages'] == 'P01;P02;P03;P04' for r in progress)
    matrix = rows(G / 'ALL28_INTEGRATED_EVIDENCE.tsv')
    assert len(loci) == len(index) == 23126 and len(matrix) == 507 * 28
    assert len({(r['marker_id'], r['Genome_ID']) for r in matrix}) == len(matrix)
    cohort = {r['Genome_ID']: (r['Species_current'], r['Genus']) for r in matrix}
    assert len(cohort) == 507 and sum(v[0] == LP for v in cohort.values()) == 411
    panel = {r['blast_id']: r for r in rows(C / 'ALL28_FINAL_REFERENCE_METADATA.tsv')}
    classifications = rows(BASE / 'LAB_FM_PIPELINE_P05_PROTEOME_SEARCH_v001' / 'ALL28_CANDIDATE_CLASSIFICATION.tsv')
    e3 = {(r['marker_id'], r['Protein_ID']): r for r in classifications
          if r['evidence'] == 'E3' and r['classification'] == 'family_supported'}
    assert set(index) == set(e3)
    for key, r in index.items():
        assert all(r[k] == e3[key][k] for k in ('Genome_ID', 'Protein_SHA256', 'Species_current', 'Genus', 'family'))
    count_matrix = Counter((r['marker_id'], r['Genome_ID']) for r in loci)
    assert all(count_matrix[r['marker_id'], r['Genome_ID']] == int(r['evidence_E3']) for r in matrix)
    marker_summary = []
    architecture = []
    cds_families = []
    sequence_groups = []
    for source in ('ALL28_SUPPORTED_SEQUENCE_DIVERSITY.tsv', 'LPLANTARUM_DIVERSITY_SUMMARY.tsv'):
        summary = rows(P / source)
        assert len(summary) == len({r['marker_id'] for r in summary}) == 28
        for r in summary:
            lp = r['scope'] == 'Lplantarum'
            group = [x for x in loci if x['marker_id'] == r['marker_id'] and (not lp or x['Species_current'] == LP)]
            nt_by_aa = defaultdict(set)
            aa_by_nt = defaultdict(set)
            bins = defaultdict(list)
            for x in group:
                bins[x['family'], x['architecture']].append(x)
                if x['CDS_SHA256']:
                    nt_by_aa[x['Protein_SHA256']].add(x['CDS_SHA256'])
                    aa_by_nt[x['CDS_SHA256']].add(x['Protein_SHA256'])
            copies = Counter(x['Genome_ID'] for x in group)
            assert len(copies) == int(r['supported_assemblies'])
            assert len(group) == int(r['loci']) and len(aa_by_nt) == int(r['CDS_variants'])
            assert len({x['Protein_SHA256'] for x in group}) == int(r['unique_AA'])
            assert all(len(v) == 1 for v in aa_by_nt.values())
            for (family, domains), members in sorted(bins.items()):
                architecture.append(dict(marker=r['marker'], scope=r['scope'], family=family,
                                         architecture=domains, **stats(members)))
            for protein, cds in sorted(nt_by_aa.items()):
                if len(cds) > 1:
                    cds_families.append(dict(marker=r['marker'], scope=r['scope'], AA_sha256=protein,
                                             distinct_CDS=len(cds), CDS_hashes=joined(cds)))
            for threshold in (90, 95):
                groups = defaultdict(list)
                key = ('Lplantarum' if lp else 'all') + '_group' + str(threshold)
                for x in group:
                    groups[x[key]].append(x)
                assert len(groups) == int(r['groups' + str(threshold)])
                for level, col in [('species', 'Species_current'), ('genus', 'Genus')]:
                    denominator = Counter((s if level == 'species' else g) for s, g in cohort.values()
                                          if not lp or s == LP)
                    for gid, members in sorted(groups.items()):
                        for taxon in sorted({x[col] for x in members}):
                            subset = [x for x in members if x[col] == taxon]
                            sequence_groups.append(dict(marker=r['marker'], scope=r['scope'], threshold=threshold,
                                                        sequence_group=gid, taxon_level=level, taxon=taxon,
                                                        sampled_assemblies=denominator[taxon], **stats(subset)))
            marker_summary.append(r | dict(AA_with_multiple_CDS=sum(len(v) > 1 for v in nt_by_aa.values()),
                                           CDS_excess_within_identical_AA=sum(len(v)-1 for v in nt_by_aa.values()),
                                           multicopy_assemblies=sum(n > 1 for n in copies.values()),
                                           max_copies=max(copies.values(), default=0),
                                           exact_translation=sum(x['cds_qc'] == 'exact' for x in group),
                                           alternative_start=sum(x['cds_qc'] == 'alternative_start' for x in group)))
    write('MARKER_DIVERSITY', marker_summary)
    write('DOMAIN_ARCHITECTURES', architecture)
    write('IDENTICAL_AA_MULTIPLE_CDS', cds_families)
    write('SEQUENCE_GROUP_TAXA', sequence_groups)
    write('COHORT_TAXA', [dict(species=s, genus=g, assemblies=n)
                         for (s, g), n in sorted(Counter(cohort.values()).items())])
    write('COPY_NUMBER_HISTOGRAM', rows(P / 'SUPPORTED_COPY_NUMBER_HISTOGRAM.tsv'))
    write('COPY_NUMBER_BY_ASSEMBLY', rows(P / 'ALL28_SUPPORTED_COPY_NUMBER.tsv'))
    analyze_trees(index, e3, panel)


def analyze_trees(index, e3, panel):
    register = rows(P / 'FUNCTIONAL_RESIDUE_REGISTER.tsv')
    audit, aliases_out, loci_out, ref_out = [], [], [], []
    branches, memberships, coexist, site_detail, site_counts = [], [], [], [], []
    focus = {
        'AdhE_fusion.062', 'Pox_PF02776.299', 'dPGM.034', 'iPGM.006',
        'Nox_like.145', 'Npr_like.115', 'ADH_zinc_MDR.009', 'ADH_zinc_MDR.042',
        'FBA_II.002', 'FBA_II.006', 'TPI.041', 'TPI.062'
    }
    focus_members = defaultdict(list)
    tree_counts = Counter()
    all_family_loci = set()
    for family in rows(P / 'PHYLOGENETIC_FAMILY_MANIFEST.tsv'):
        name = family['group']
        d = P / family['directory']
        for checkpoint in ('_PREPARED.json', '_ALIGNMENT.json', '_TREE.json'):
            path = d / checkpoint
            if path.exists():
                for f, digest in json.loads(path.read_text()).items():
                    assert hashlib.sha256((P / f).read_bytes()).hexdigest() == digest, f
        review = fasta(d / 'review.aln.faa')
        primary = fasta(d / 'primary.aln.faa')
        assert {k: s.replace('-', '') for k, s in primary.items()} == fasta(d / 'primary_input.faa')
        assert {k: s.replace('-', '') for k, s in review.items()} == fasta(d / 'all_review.faa')
        assert all('S' + hashlib.sha256(s.replace('-', '').encode()).hexdigest() == k for k, s in review.items())
        refs = rows(d / 'reference_map.tsv')
        local = rows(d / 'locus_map.tsv')
        assert len(local) == int(family['loci'])
        at = defaultdict(list)
        for r in local:
            key = family['marker_id'], r['Protein_ID']
            all_family_loci.add(key)
            x = index[key]
            assert r['tip'] == 'S' + x['Protein_SHA256'] and r['tip'] in review
            assert all(r[k] == x[k] for k in ('Protein_SHA256', 'Genome_ID', 'Species_current', 'Genus', 'family'))
            at[r['tip']].append(r)
        for r in refs:
            assert r['tip'] in review and r['tip'] == 'S' + panel[r['frozen_ref']]['sequence_sha256']
            assert r['evidence'] == panel[r['frozen_ref']]['evidence_class']
        assert set(review) == set(at) | {r['tip'] for r in refs}
        retained = [i for i, col in enumerate(zip(*primary.values())) if sum(c in AA for c in col) >= .70 * len(primary)]
        representative = {}
        alias = {}
        for t, s in sorted(primary.items()):
            seq = ''.join(s[i] for i in retained)
            alias[t] = representative.setdefault(seq, t)
        assert alias == {r['alignment_tip']: r['tree_tip'] for r in rows(d / 'tree_tip_aliases.tsv')}
        tree_path = d / 'p06_ml.treefile'
        qc = json.loads((d / 'primary.qc.json').read_text())
        assert len(retained) == qc['occupancy70_columns']
        assert len(representative) == qc['distinct_masked_tips']
        completed = tree_path.exists()
        meta = dict(group=name, state='ML' if completed else 'HOLD', review_rows=len(review),
                    primary_rows=len(primary), primary_columns=qc['cols'], retained_columns=len(retained),
                    pre_collapse_informative=qc['informative_occupancy70'], distinct_masked_rows=len(representative),
                    masked_collapses=len(primary)-len(representative), excluded_review_rows=len(review)-len(primary),
                    ML_tips='', ML_informative='', model='', log_likelihood='', tree_length='',
                    internal_edges='', strong_edges='', status=qc['QC'], **stats(local))
        strong_sides = []
        if completed:
            tree_tips, edges = partitions(tree_path)
            assert fasta(d / 'tree_input.faa') == {t: seq for seq, t in representative.items()}
            assert tree_tips == set(representative.values())
            iq = (d / 'p06_ml.iqtree').read_text()
            assert 'SH-aLRT support (%) / ultrafast bootstrap support (%)' in iq
            terms = {'model': r'Model of substitution: (\S+)', 'log_likelihood': r'Log-likelihood of the tree: (\S+)',
                     'ML_informative': r'Number of parsimony informative sites: (\d+)',
                     'tree_length': r'Total tree length \(sum of branch lengths\): (\S+)'}
            meta.update({k: re.search(v, iq).group(1) for k, v in terms.items()})
            informative = sum(sum(n >= 2 for n in Counter(c for c in col if c in AA).values()) >= 2
                              for col in zip(*representative))
            assert informative == int(meta['ML_informative'])
            assert abs(sum(edge[2] for edge in edges) - float(meta['tree_length'])) < .00011
            tree_loci = defaultdict(list)
            for t, members in at.items():
                if t in alias:
                    tree_loci[alias[t]].extend(members)
            internal = [edge for edge in edges if 1 < len(edge[0]) < len(tree_tips)-1]
            for n, (side, label, length) in enumerate(internal, 1):
                sh, uf = map(float, label.split('/'))
                strong = sh >= 80 and uf >= 95
                edge_id = f'{name}.{n:03d}'
                sides = sorted([side, tree_tips-side], key=lambda v: (len(v), min(v)))
                genomes = []
                for suffix, tips in zip('AB', sides):
                    side_id = edge_id + suffix
                    data = [r for t in tips for r in tree_loci.get(t, [])]
                    genomes.append({r['Genome_ID'] for r in data})
                    reference_ids = [r['frozen_ref'] for r in refs if alias.get(r['tip']) in tips]
                    branches.append(dict(group=name, edge=edge_id, side=side_id, SH_aLRT=sh, UFBoot=uf,
                                         strong=int(strong), branch_length=length, masked_tips=len(tips),
                                         references=joined(reference_ids), species_names=joined(r['Species_current'] for r in data),
                                         genus_names=joined(r['Genus'] for r in data), **stats(data)))
                    memberships.extend(dict(side=side_id, tree_tip=t) for t in sorted(tips))
                    if edge_id in focus:
                        for t in tips:
                            focus_members[name, t].append(side_id)
                    if strong:
                        strong_sides.append((len(tips), side_id, tips, sh, uf))
                if strong:
                    for genome in sorted(genomes[0] & genomes[1]):
                        lists = [[r for t in tips for r in tree_loci.get(t, []) if r['Genome_ID'] == genome]
                                 for tips in sides]
                        coexist.append(dict(group=name, edge=edge_id, Genome_ID=genome,
                                            species=lists[0][0]['Species_current'],
                                            A_loci=joined(r['Protein_ID'] for r in lists[0]),
                                            B_loci=joined(r['Protein_ID'] for r in lists[1])))
            meta.update(ML_tips=len(tree_tips), internal_edges=len(internal),
                        strong_edges=len(strong_sides)//2)
            assert len(internal) == len(tree_tips)-3
        for t in sorted(review):
            ml = alias.get(t, '') if completed else ''
            ref_ids = [r['frozen_ref'] for r in refs if r['tip'] == t]
            aliases_out.append(dict(group=name, full_AA_tip=t, ML_tip=ml, loci=len(at.get(t, ())),
                                    references=joined(ref_ids),
                                    state='ML' if ml else 'HOLD' if not completed else 'review_only'))
        for r in local:
            key = family['marker_id'], r['Protein_ID']
            loci_out.append(dict(group=name, ML_tip=alias.get(r['tip'], '') if completed else '',
                                 original_locus=e3[key]['locus_tag'], accession=e3[key]['Accession'], **r))
        for r in refs:
            ml = alias.get(r['tip'], '') if completed else ''
            matches = sorted(s for s in strong_sides if ml in s[2])
            best = matches[0] if matches else ('', '', set(), '', '')
            ref_out.append(dict(group=name, ML_tip=ml, smallest_strong_side=best[1], SH_aLRT=best[3],
                                UFBoot=best[4], exact_AA_loci=len(at.get(r['tip'], ())),
                                masked_tip_loci=len(tree_loci.get(ml, [])) if ml else 0,
                                source=panel[r['frozen_ref']]['literature_source'], **r))
        sites = defaultdict(list)
        for r in rows(d / 'residue_mapping.tsv'):
            t = r['tip']
            col = int(r['alignment_column'])-1
            assert r['observed_AA'] == review[t][col]
            reference = next(x['tip'] for x in refs if x['frozen_ref'] == r['reference'])
            assert review[reference][col] == r['reference_AA']
            assert sum(c != '-' for c in review[reference][:col+1]) == int(r['reference_position'])
            left, right = max(0,col-5), col+6
            window = review[t][left:right]
            ref_window = review[reference][left:right]
            comparable = sum(a in AA and b in AA for a, b in zip(window, ref_window))
            site_detail.append(r | dict(candidate_window=window, reference_window=ref_window,
                                       comparable_window_columns=comparable, loci=len(at.get(t, ())),
                                       assemblies=len({x['Genome_ID'] for x in at[t]})))
            sites[(r['reference'], r['reference_position'], r['site_type'], r['alignment_column'])].append(
                (t, r['observed_AA'], comparable, sum(c in AA for c in ref_window)))
        for (ref, position, site_type, col), data in sites.items():
            assert {t for t, _, _, _ in data} == set(at)
            for char in sorted({c for _, c, _, _ in data}):
                selected = [(t, n, m) for t, c, n, m in data if c == char]
                members = [x for t, _, _ in selected for x in at[t]]
                site_counts.append(dict(group=name, reference=ref, position=position, site_type=site_type,
                                        alignment_column=col, observed_AA=char,
                                        locally_complete=sum(n == m for _, n, m in selected),
                                        min_comparable_columns=min(n for _,n,_ in selected),
                                        max_comparable_columns=max(n for _,n,_ in selected), **stats(members)))
        tree_counts[meta['state']] += 1
        audit.append(meta)
    assert tree_counts == {'ML': 9, 'HOLD': 2}
    assert len(all_family_loci) == len(loci_out) == 7574
    assert len({(r['reference'], r['position']) for r in site_counts}) == 8
    focus_rows = [r for r in branches if r['edge'] in focus]
    assert len(focus_rows) == 2 * len(focus)
    locus_by_aa = defaultdict(list)
    for r in loci_out:
        locus_by_aa[r['group'], r['tip']].append(r)
    ml_by_aa = {(r['group'], r['full_AA_tip']): r['ML_tip'] for r in aliases_out}
    split_sites = defaultdict(list)
    for r in site_detail:
        group, t = r['group'], r['tip']
        for side in focus_members[group, ml_by_aa[group, t]]:
            split_sites[side, r['reference'], r['reference_position'], r['observed_AA']].extend(locus_by_aa[group, t])
    write('FOCUS_SPLITS', focus_rows)
    write('FOCUS_SPLIT_RESIDUES', [dict(side=side, reference=ref, position=pos, observed_AA=aa, **stats(data))
                                  for (side, ref, pos, aa), data in sorted(split_sites.items())])
    for name, data in [('TREE_AUDIT', audit), ('AA_TIP_MAP', aliases_out), ('TREE_LOCUS_MAP', loci_out),
                       ('REFERENCE_PLACEMENT', ref_out), ('TREE_SPLITS', branches),
                       ('TREE_SPLIT_MEMBERSHIP', memberships), ('COEXISTENCE_STRONG_SPLITS', coexist),
                       ('FUNCTIONAL_RESIDUE_REGISTER', register), ('RESIDUE_LOCAL_QC', site_detail),
                       ('RESIDUE_COUNTS', site_counts)]:
        write(name, data)


if __name__ == '__main__':
    main()

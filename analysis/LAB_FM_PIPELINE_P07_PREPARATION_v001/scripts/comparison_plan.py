from select_panel import OUT, write

PANELS = {
    'Npr': (['NPR_A_C42','NPR_B_C42','NPR_B_UNRESOLVED42'], ['2NPX:A'],
            'Fit conserved core, then inspect two flanking anchors around 2NPX C42; compare NADH/FAD pocket only where modeled',
            'Retained C42; anchor correspondence; no residue transfer at unresolved columns',
            'Test whether backbone correspondence resolves C42; retain unresolved if anchors disagree or local confidence is low. Gap alone cannot establish deletion.'),
    'dPGM': (['DPGM_A','DPGM_B'], ['1E58:A'],
             'Fit PF00300 core and compare active-site loop and phosphohistidine neighborhood',
             'P62707 H11 ↔ 1E58 auth H10; mark phosphorylated reference state',
             'Shared fold and plausible geometry support site correspondence; catalytic phosphorylation/activity requires independent evidence.'),
    'Pox': (['POX_A','POX_B'], ['1POW:A','3EY9:A'],
            'Fit each Pfam module; inspect ThDP and FAD neighborhoods in ligand-bearing references with chain/interface context',
            '1POW E59, Q122, V394 and proposed redox F479; FAD contacts pending chain-coordinate qualification',
            'Conserved cofactor geometry can coexist with distinct reactions. 1POW is shorter than P37063; P07003 represents a distinct reaction.'),
    'AdhE': (['ADHE_WCFS1','ADHE_LABG0064'], ['6TQH:A'],
             'Compare visible common core and domains individually; record uncovered intervals and interdomain orientation separately',
             '6TQH/P0A9Q7 C246, E335, H367; score only resolved and aligned regions',
             'Short CDS extent and monomer folds are interpretable; spirosome assembly and activity require independent evidence.'),
    'TPI': (['TPI_LP_MODAL'], ['1TRE:A'],
            'Fit full barrel and assess local catalytic residues and adjacent active-site loop',
            '1TRE K11/H95/E167; verify coordinate visibility in A and use B as sensitivity check',
            'Experimental homolog benchmarks catalytic geometry; partial experimental coordinate coverage and static conformations limit comparison.'),
}


def candidate(name):
    return 'P07_'+name


def main():
    matrix = []
    for family,(names,refs,local,sites,limits) in PANELS.items():
        names = list(map(candidate,names))
        pairs = [(a,b) for i,a in enumerate(names) for b in names[i+1:]]
        pairs += [(a,b) for a in names for b in refs]
        for a,b in pairs:
            matrix.append(dict(family=family, candidate_a=a, comparator_b=b, experimental_references=';'.join(refs),
                               global_method='US-align or TM-align on coordinate-bearing chains; report both length normalizations, TM-scores, RMSD and aligned count/coverage',
                               local_method=local, residue_mapping=sites,
                               predicted_structure_QC='Check exact sequence; plot global and local pLDDT and inspect PAE within and across domains where available; report missing confidence data',
                               interpretation_and_limitations=limits))
    write(OUT/'P07_STRUCTURAL_COMPARISON_MATRIX.tsv',matrix)


if __name__=='__main__':
    main()

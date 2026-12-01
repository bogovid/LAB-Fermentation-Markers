from select_panel import OUT, P, C, G, fasta, rows, write, sha

SOURCE = OUT/'sources'
REFS = fasta(C/'ALL28_FINAL_REFERENCE_SEQUENCES.faa')
PANEL = rows(OUT/'P07_CANDIDATE_SELECTION.tsv')
DEPOSITED = fasta(SOURCE/'RCSB_entities.faa')
for entity_file in sorted(SOURCE.glob('*_entity.faa')):
    DEPOSITED.update(fasta(entity_file))
R = 'https://www.rcsb.org/structure/'
M = 'https://www.ebi.ac.uk/thornton-srv/m-csa/entry/'
CONFIG = [
    ('2NPX','A','UM028__PDB_2NPX_1','447','NADH/FAD; oxidized C42 state in deposited experiment'),
    ('1E58','A','UM008__P62707','249','Catalytic His10 partly phosphorylated; initiator M absent from deposited entity'),
    ('1POW','A;B','UM026__P37063','585','Wild-type entry; 1170/1170 modeled in assembly; 18 residues shorter than frozen P37063'),
    ('3EY9','A;B','UM026__P07003','572','Ubiquinone-linked reaction comparator; 1142/1144 residues modeled across assembly'),
    ('6TQH','A','UM021__P0A9Q7','891','Extended spirosome; 2576/3564 modeled across assembly; do not infer interface from monomer'),
    ('13HE','A','UM021__PDB_13HE_1','861','Spirosome from visual proteomics; P06 construct review flag; optional assembly comparator'),
    ('1TRE','A;B','UM005__PDB_1TRE_1','255','508/510 modeled in assembly; both chains map to one deposited entity'),
    ('1EJJ','A','UM008__PDB_1EJJ_1','511','Mn-dependent iPGM; retained registry control'),
    ('1B57','A;B','UM004__P0AB71.2','358','Initiator M absent; PDB author residue n maps to frozen n+1 for curated sites'),
    ('5VN0','A;B','UM027__PDB_5VN0_1','518','NADH-bound NOX; tagged N and C termini in deposited entity; native residue crosswalk pending'),
]
REL = {
    'Npr_like': ['2NPX'],
    'dPGM': ['1E58'],
    'Pox_PF02776': ['1POW','3EY9'],
    'AdhE_fusion': ['6TQH','13HE'],
    'TPI': ['1TRE'],
}
AF_ACCESSIONS = {'P07_DPGM_A':'Q88YY8','P07_DPGM_B':'Q88T35','P07_POX_B':'P37063',
                 'P07_ADHE_WCFS1':'F9ULK9','P07_TPI_LP_MODAL':'Q88YH4'}


def metrics(aligned_a, aligned_b):
    paired = [(a,b) for a,b in zip(aligned_a, aligned_b, strict=True) if a!='-' and b!='-']
    return (len(paired), round(100*sum(a==b for a,b in paired)/len(paired),3),
            round(100*len(paired)/len(aligned_a.replace('-','')),3),
            round(100*len(paired)/len(aligned_b.replace('-','')),3))


def structure_audit():
    refs = []
    for pdb, chain, ref, length, note in CONFIG:
        full = REFS[ref]
        dep = DEPOSITED.get(pdb+'_entity1')
        if dep:
            assert len(dep)==int(length) and dep in full
        refs.append(dict(pdb=pdb, chain=chain, frozen_reference=ref,
                         frozen_length=len(full), deposited_length=length,
                         sequence_status='FULL_EXACT_REFERENCE' if dep==full else
                         'EXACT_SUBSEQUENCE_REFERENCE' if dep else 'METADATA_ONLY',
                         deposited_sha256=sha(dep) if dep else '',
                         entity_coverage_of_frozen_pct=round(100*len(dep)/len(full),3) if dep else '',
                         source=R+pdb, limitations=note))
    write(OUT/'P07_REFERENCE_STRUCTURES.tsv',refs)
    verified = []
    alignments = {g:fasta(P/'results/families'/g/'review.aln.faa') for g in REL}
    structures = []
    for c in PANEL:
        cid,g = c['candidate_id'],c['group']
        al = alignments[g]
        sequence = al['S'+c['sha256']]
        assert sequence.replace('-','')==fasta(OUT/'P07_INDIVIDUAL_FASTA'/f'{cid}.faa')[cid]
        for pdb, chain, ref, length, note in CONFIG:
            if pdb not in REL[g]:
                continue
            ref_aln = al['S'+sha(REFS[ref])]
            frozen_metrics = metrics(sequence, ref_aln)
            dep = DEPOSITED.get(pdb+'_entity1')
            if dep:
                offset = REFS[ref].index(dep)
                i = 0
                trimmed = []
                for aa in ref_aln:
                    if aa != '-':
                        i += 1
                    trimmed.append(aa if aa!='-' and offset<i<=offset+len(dep) else '-')
                match = metrics(sequence, ''.join(trimmed))
                exact = dep == sequence.replace('-','')
            else:
                match = ('','','','')
                exact = False
            structures.append(dict(candidate_id=cid,database='PDB',accession=pdb,chain=chain,
                                   source=R+pdb, lookup_status='COMPARATOR_CHECKED_EXACT_SEARCH_NOT_CHECKED',
                                   retrieval='ENTITY_FASTA' if dep else 'ENTRY_METADATA_ONLY',
                                   classification='FULL_EXACT' if exact else 'HOMOLOG',
                                   paired_residues=match[0], identity_pct=match[1], candidate_coverage_pct=match[2],
                                   reference_coverage_pct=match[3], frozen_ref=ref,
                                   frozen_reference_identity_pct=frozen_metrics[1],
                                   frozen_reference_candidate_coverage_pct=frozen_metrics[2],
                                   limitations=note))
        a = AF_ACCESSIONS.get(cid,'')
        query = 'https://alphafold.com/entry/AF-'+a+'-F1' if a else 'https://alphafold.com/'
        structures.append(dict(candidate_id=cid,database='AlphaFold DB',accession=a,chain='',source=query,
                               lookup_status='NOT_CHECKED',retrieval='UNAVAILABLE',classification='UNKNOWN',
                               paired_residues='',identity_pct='',candidate_coverage_pct='',reference_coverage_pct='',
                               frozen_ref='',frozen_reference_identity_pct='',
                               frozen_reference_candidate_coverage_pct='',
                               limitations='AFDB entry/API unavailable' if a else 'No exact accession in frozen panel; exact sequence search unavailable'))
        if cid=='P07_TPI_LP_MODAL':
            structures[-1].update(
                retrieval='UNIPROT_CROSS_REFERENCE_ONLY', classification='EXACT_ACCESSION_MODEL_UNVERIFIED',
                limitations='UniProt Q88YH4 lists AlphaFold DB and AlphaFill 1–252; frozen Q88YH4 AA equals candidate; model payload and sequence unavailable')
            structures[-1]['source'] += ';https://www.uniprot.org/uniprot/F9UM12'
        if not any(r['candidate_id']==cid and r['classification']=='FULL_EXACT' for r in structures):
            verified.append(cid)
    write(OUT/'P07_EXISTING_STRUCTURE_AUDIT.tsv',structures)
    (OUT/'P07_NEW_PREDICTIONS.faa').write_text(''.join(
        (OUT/'P07_INDIVIDUAL_FASTA'/f'{cid}.faa').read_text() for cid in verified))
    print(f'Confirmed suitable exact structures: {len(PANEL)-len(verified)}; conditional upper budget: {len(verified)}')


def residues():
    retained = {'iPGM':('1EJJ','A'),'Npr_like':('2NPX','A'),'TPI':('1TRE','A;B')}
    original = rows(P/'FUNCTIONAL_RESIDUE_REGISTER.tsv')
    assert len(original)==17
    qualified = []
    unresolved = []
    def add(group,ref,pdb,chain,pos,author,aa,role,evidence,status):
        assert REFS[ref][pos-1]==aa, (ref,pos)
        qualified.append(dict(group=group,reference_accession=ref,pdb=pdb,chain=chain,
                              reference_coordinate=pos,pdb_author_residue=author,AA=aa,role=role,
                              evidence=evidence,status=status))
    for r in original:
        g = r['group']
        if r['status']=='map':
            pdb, chain = retained[g]
            pos = int(r['position_1based'])
            assert DEPOSITED[pdb+'_entity1']==REFS[r['frozen_ref']]
            add(g,r['frozen_ref'],pdb,chain,pos,pos,r['residue'],r['site_type'],r['source'],'RETAINED_P06')
    add('dPGM','UM008__P62707','1E58','A',11,10,'H','Catalytic phosphohistidine',
        R+'1E58','QUALIFIED_PDB_EXPERIMENT')
    for pos, aa, function in [(246,'C','AlDH catalytic nucleophile'),(335,'E','AlDH catalytic site; cofactor-associated geometry'),
                              (367,'H','AlDH catalytic site')]:
        add('AdhE_fusion','UM021__P0A9Q7','6TQH','A',pos,pos,aa,function,
            'https://doi.org/10.1038/s41467-020-15214-y','QUALIFIED_STRUCTURE_AND_PRIMARY_LITERATURE')
    for pos, aa, function in [(59,'E','Acid/base activation of ThDP'),(122,'Q','Stabilizes ThDP-bound intermediate'),
                              (394,'V','Steric positioning of ThDP-bound intermediate'),
                              (479,'F','Intercofactor redox pathway; proposed role, not direct FAD binding')]:
        add('Pox_PF02776','UM026__P37063','1POW','A',pos,pos,aa,function,
            M+'274/; https://doi.org/10.1126/science.8438155','QUALIFIED_CURATED_SITE_WITH_PDB_LINK')
    for author, aa, role in [(182,'E','Catalytic acid/base'),(110,'H','Zn coordination'),
                              (226,'H','Zn coordination'),(264,'H','Zn coordination')]:
        add('FBA_II','UM004__P0AB71.2','1B57','A',author+1,author,aa,role,
            M+'52/pdb_homologues/','QUALIFIED_MCSA_AND_EXACT_CHAIN_SEGMENT')
    reasons = {
        'Npr_like':'NADH pocket established in 2NPX:A (doi:10.1111/j.1432-1033.1993.tb19889.x); exact contact list and numbered atoms pending',
        'Nox_like':'5VN0 A/B NADH-bound; tag and native coordinate reconciliation pending',
        'Pox_PF02776':'ThDP sites qualified; FAD pocket established by bound FAD in 1POW A/B; directly contacting residues and geometry pending',
        'AdhE_fusion':'Three AlDH sites qualified; additional NAD-contact/ADH-site transfer and candidate mapping remain open',
        'ADH_zinc_MDR':'Differential activity evidence does not supply validated residue-level PDB mapping for P25437',
        'FBA_I_PF00274':'No verified PDB chain and residue crosswalk for frozen Q97TN4.1',
        'FBA_I_PF01791':'No verified PDB chain and residue crosswalk for frozen P0A991.2',
    }
    resolved = {'dPGM','FBA_II'}
    for r in original:
        if r['status']=='pending' and r['group'] not in resolved:
            g = r['group']
            unresolved.append(r | dict(P07_status='PARTIALLY_QUALIFIED' if g in {'Pox_PF02776','AdhE_fusion'}
                                       else 'UNRESOLVED', remaining=reasons[g]))
    assert sum(r['status']=='RETAINED_P06' for r in qualified)==8
    write(OUT/'P07_FUNCTIONAL_RESIDUES_QUALIFIED.tsv',qualified)
    write(OUT/'P07_FUNCTIONAL_RESIDUES_UNRESOLVED.tsv',unresolved)
    print('Residue register:',len(original),'original;',len(qualified)-8,'new qualified sites;',len(unresolved),'pending/partial records')


if __name__=='__main__':
    structure_audit()
    residues()

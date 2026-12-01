# P07.1 Priprema strukturnog panela

Panel za Indian Journal of Microbiology sadrži deset E3 kandidata iz zamrznutih P05/P06 podataka. Priloženi su neizmenjeni pojedinačni FASTA zapisi, audit struktura, kvalifikovane i otvorene funkcionalne pozicije i plan poređenja. Izvršeno je **0 predikcija**. [Izbor i obrazloženje](P07_SELECTION_RATIONALE.md) · [QC](P07_PREPARATION_QC.md)

- [Izbor kandidata](P07_CANDIDATE_SELECTION.tsv) i [rangirane zamene](P07_ALTERNATIVE_CANDIDATES.tsv)
- [Pun panel](P07_MINIMAL_PANEL.faa), [pojedinačni FASTA](P07_INDIVIDUAL_FASTA/) i [uslovni predikcioni skup](P07_NEW_PREDICTIONS.faa)
- [Audit dostupnosti](P07_EXISTING_STRUCTURE_AUDIT.tsv) i [eksperimentalni komparatori](P07_REFERENCE_STRUCTURES.tsv)
- [Kvalifikovane rezidue](P07_FUNCTIONAL_RESIDUES_QUALIFIED.tsv) i [otvoreni zapisi](P07_FUNCTIONAL_RESIDUES_UNRESOLVED.tsv)
- [Unapred definisana poređenja](P07_STRUCTURAL_COMPARISON_MATRIX.tsv)
- [Poreklo podataka](sources/README.md), [dnevnik pristupa bazama](logs/external_lookup.log) i [kontrolne sume](SHA256SUMS.txt)

**Budžet.** Uslovni FASTA obuhvata do deset modela. Broj stvarno potrebnih novih modela ostaje otvoren dok se ne provere direktni PDB i AlphaFold DB sekvencijski rezultati. Potvrđene prikladne postojeće strukture koriste se unutar istog panela i imaju budžetski trošak nula. Rangirane zamene su opcije za pojedinačna mesta, uz ponovnu proveru arhitekture, para i dostupnosti.

Za reprodukciju iz ovog direktorijuma pokrenuti redom:

    python -B scripts/select_panel.py
    python -B scripts/prepare_audit.py
    python -B scripts/comparison_plan.py
    python -B scripts/validate.py
    sha256sum -c SHA256SUMS.txt

# LAB FM P06 — evolutivna i funkcionalna raznovrsnost

Paket koristi P05 dokaze iz originalnih 507 sklapanja i 28 markera. Pripremljeno je 11 odvojenih FASTA skupova za osam prioritetnih markera, sa mapama originalnih lokusa, referenci i oznaka poravnanja. Izvršene su priprema i kratke tehničke probe.

Tri obavezne globalne TSV datoteke trenutno sadrže šeme kolona. Komanda ./run.sh diversity popunjava ih za svih 28 markera. Datoteke u tests/ sadrže stvarne rezultate kratkih tehničkih proba. Stanje pri isporuci je u config/output_state.tsv.

Iz ovog direktorijuma pokrenuti ./run.sh diversity, zatim ./run.sh align, pa ./run.sh trees. Svaka faza se nastavlja ponavljanjem iste komande. Napredak se prati komandom watch -n 15 './run.sh status'. Pre pokretanja integritet se proverava komandom sha256sum -c SHA256SUMS.txt.

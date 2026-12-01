# Okruženje

Ubuntu WSL2 i Python 3.11 ili noviji sa standardnom bibliotekom. P02 koristi BLAST+ i HMMER. Fresh Pfam režim očekuje prethodno presovanu bazu. Sintetički integracioni test presuje lokalnu testnu GA HMM datoteku u privremenom direktorijumu. MAFFT je zabeležen radi budućeg interfejsa.

Pfam-A 38.2 ima 30.134 profila. Lokalna baza je u LAB_Genome_Platform/databases/pfam. Otisak glavne HMM datoteke fiksiran je u konfiguraciji. Kontrolne sume Pfam snimka iz prethodnog paketa nalaze se u logs/pfam_snapshot_identity.txt. Putanje Prokka ulaza vode na Windows particiju. Za portovanje treba podesiti prokka_root, izvore matrice i hitova, putanje panela i lokalnu bazu.

U vreme pregleda dostupno je 6 logičkih CPU, približno 7,6 GiB RAM i 859 GiB slobodnog prostora na WSL disku.

# LAB FM P05.1 — referentni paneli

Paket sadrži panele za 28 fermentacionih markera, poređenja unutar panela, Pfam-A 38.2 arhitekture i procenu spremnosti za nezavisnu pretragu. Podaci su organizovani po originalnim identifikatorima UM001–UM028. Jedna puna sekvenca može pripadati većem broju panela ili referentnih zapisa.

U `ALL28_REFERENCE_PANEL_STATUS.tsv` su broj i nivo dokaza po ulozi. `ALL28_REFERENCE_METADATA.tsv` povezuje sekvence sa accession brojevima, verzijama kad su dostupne, organizmima, EC brojevima, izvorima, DOI oznakama i kontrolnim sumama. `panels/` sadrži pojedinačne FASTA datoteke. `ALL28_REFERENCE_FAMILY_MAP.tsv` povezuje Pfam, sličnost prema diferencijalnim referencama i grupe zavisnih sekvenci. `ALL28_SEARCH_READINESS.tsv` daje dozvoljeni obim primene i prepreke po markeru.

Iz korena paketa proveriti integritet komandom `sha256sum -c SHA256SUMS.txt`. Skripta `scripts/reproduce.sh` regeneriše referentne izlaze u radnoj kopiji, uz pristup ulaznim paketima na originalnim relativnim lokacijama i proverenom lokalnom Pfam skupu. Komande i verzije su u `logs/`. U `config/` su pravila odabira, porodice i pragovi. `inputs/` sadrži zamrznute javne i nasleđene sekvence, pa repriza poređenja može da radi bez mreže.

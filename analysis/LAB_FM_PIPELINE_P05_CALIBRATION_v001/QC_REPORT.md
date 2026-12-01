# QC P05.2

**PASS za integritet, referentna izvršavanja i konzistentnost datoteka.** Biološka spremnost i ograničenja su u zasebnim tabelama.

- Svih 76 datoteka iz P05.1 prolazi kontrolu. Stari referentni nizovi očuvani su prema SHA256. Dodati podaci sačuvani su u novom direktorijumu.
- Provereni su model i četiri Pfam indeksa. HMMER log pokriva sve jedinstvene referentne nizove i završava uspešno.
- BLASTP je izvršen odvojeno za svaki panel. Proverena je pripadnost upita/subjekta panelu i prisustvo samopogotka za svako članstvo.
- Proverena je primena svih pet nivoa dokaza i prioritet konfliktnih nalaza. Registar proračuna sadrži status kada eksperimentalni test nije izvodljiv.
- Poređenja su referentna. Masovna pretraga proteoma, TBLASTN, filogenija i AlphaFold nisu izvršeni.

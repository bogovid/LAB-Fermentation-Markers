# LAB FM P05.2 — konsolidacija referentnih dokaza

Radni obim je originalnih 28 markera. Paket zamrzava pojedinačne FASTA panele, metapodatke i dve konfiguracije kriterijuma. `ALL28_DUAL_READINESS.tsv` daje odvojenu spremnost detekcije porodice i predikcije konkretnog biohemijskog ishoda. `ALL28_REMAINING_LIMITATIONS.tsv` i `config/priority_evidence.tsv` dokumentuju otvorene slučajeve.

Provera paketa se pokreće komandom `sha256sum -c SHA256SUMS.txt`. Za reprizu referentnih poređenja koristiti `bash scripts/reproduce.sh` iz radne kopije, uz prethodne pakete i Pfam bazu na originalnim relativnim lokacijama. Poređenja su ograničena na referentne FASTA panele. Nizovi iz produkcionog P01 služe isključivo za proveru identičnosti sa kohortom prema SHA256. Rezultati te provere isključuju tačna poklapanja iz evaluacije. Verzije, komande, rezultati i datoteke izvora su sačuvani u `logs/` i `inputs/`.

## Nivoi dokaza za analizirani proteinski poziv

| Nivo | Pravilo |
|---|---|
| E1 | Podržana porodica i marker-specifičan diskriminator reakcije, sa kontrolama koje imaju direktne eksperimente za odgovarajuću funkciju i diferencijalne reakcije. Pravilo mora proći unapred definisanu nezavisnu validaciju izvan kalibracionih grupa. |
| E2 | Podržana porodica, neposredni eksperimentalni ankori i diferencijalni testovi za ciljnu reakciju, kao i kvalifikovan marker-specifičan diskriminator. Spoljna validacija kriterijuma još nedostaje. |
| E3 | Kompatibilna Pfam arhitektura i podrška za ciljnu porodicu. Specifična reakcija ostaje otvorena. |
| E4 | Parcijalno poravnanje, neusaglašena arhitektura ili konkurentni i konfliktni dokazi. |
| E5 | Raspoloživi dokazi ne pružaju osnovu za ciljni poziv. |

`scripts/evidence.py` primenjuje pravila prvenstva. Parcijalni ili konfliktni dokazi imaju prvenstvo nad funkcionalnom promocijom. Nivo predikcije i izvor dokaza za referencu imaju odvojene kolone. E1 i E2 opisuju pouzdanost predikcije, uključujući kada je referentna reakcija direktno ispitana. Za kandidate iz ciljnih genoma ovde nisu dodeljivani nivoi. Navodi E3–E5 u registru odnose se na obim podrške referentne sekvence za cilj datog markera.

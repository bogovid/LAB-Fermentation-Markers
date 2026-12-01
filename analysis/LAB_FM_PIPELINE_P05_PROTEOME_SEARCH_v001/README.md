# LAB FM P05.3 — nezavisna pretraga celih proteoma

Obim obuhvata originalnih 28 markera i 507 sklapanja, uključujući 411 sklapanja vrste Lactiplantibacillus plantarum. Pojedinačni paketi pod `markers/` čuvaju BLASTP u oba smera, rezultate HMM pretrage, nove Pfam-A rezultate, FASTA, klasifikacije i kontrolne tačke.

## Ponovljivost

Iz korena paketa `bash scripts/run.sh pilots` pokreće ili proverava tri pilota. `bash scripts/run.sh all` nastavlja serijski posle tehničke kontrole sva tri pilota. Po markeru BLASTP koristi do četiri niti, a HMMER tri radne niti uz glavnu nit. SHA-256 kontrolne tačke omogućavaju proveru i ponovnu upotrebu završenih izlaza. U `logs/` su tačne komande, verzije, tehničke kontrole i merenja. Paketski manifest se proverava komandom `sha256sum -c SHA256SUMS.txt`.

## Metod

1. Prokka FAA iz verifikovanog lokalnog cache-a mapira se na originalne Windows izvore, sklapanja i lokuse. Pretraživačka baza deduplikuje samo pune identične AA nizove.
2. Prvi BLAST prolaz pretražuje celu kohortu sa svim zamrznutim referencama. Granica broja subjekata jednaka je veličini baze. Za kandidatnu selekciju lokalni pozitivni HSP koristi E ≤ 0,001, najmanje 40 bitova i najmanje 35 poravnatih pozicija. Dužina punog proteina i pokrivenost pune fuzije ne ograničavaju ovaj korak. Nezavisni HMMER prolaz traži kompatibilne kombinacije zamrznutih GA profila u celoj bazi. Raw rezultati sadrže i parcijalne profilne i diferencijalne BLAST pogotke.
3. Kandidat se zatim poredi direktno sa istim referentnim panelom. Veličina referentne baze odgovara smeru proračuna u P05.2 kalibraciji. Pune Pfam-A 38.2 arhitekture dobijaju se iz verifikovanog cache-a tačno identičnih nizova ili iz novog hmmscan prolaza. Originalni kandidati dodaju se u ovu fazu kao skup za audit. Nema nezavisnog statusa bez sekvencijskog pogodka iz prethodnog koraka.
4. Osnovni kriterijumi su zamrznuti identitet, pokrivenost upita i subjekta po HSP-u, E-vrednost, bit razlika i redosled GA profila. `pgm` koristi odvojene pozitivne reference za dPGM i iPGM prema njihovim EC vrednostima. Labavi i strogi prag su P05.2 perturbacije identiteta, pokrivenosti, E-vrednosti i bit razlike. Za slučaj koji prođe profilnu pretragu, a nema istu arhitekturu u punom skenu, čuva se konflikt.
5. E3 označava podržanu porodicu. E4 čuva parcijalne ili konfliktne dokaze. E5 obuhvata slučajeve bez dovoljne ciljne podrške, uz posebnu oznaku za diferencijalnu homologiju. Funkcionalni nivo ostaje nerešen. Za NoxE nema klasifikacije H₂O i H₂O₂.
6. Matrice koriste tri stanja za porodicu. `supported` znači barem jedan E3 lokus, `uncertain` označava E4 bez E3 lokusa, a `nondetection` označava odsustvo ciljne detekcije po primenjenim kriterijumima. Tabela preostalih nedetekcija uključuje posebna stanja `nondetection` i `uncertain` za sklapanja bez E3. U funkcionalnoj matrici `unresolved` označava prisutne porodične ili parcijalne dokaze, a `not_evaluable` odsustvo takvog osnova. Udeo `possible_upper_prevalence_pct` deskriptivno uključuje sva nesigurna sklapanja, bez interpretacije kao statistički interval.

Dodatni homolog je podržani E3 lokus izostavljen iz originalnog markera. Preostali novootkriveni kandidati imaju niži nivo dokaza. Prevalencija se računa po markeru i sklapanju, a zbir lokusa razdvaja jedinstvene proteinske lokuse i marker–lokus asocijacije.

Oznake Prokka ostaju korisne za poređenje. Nedetekcije u prevedenom proteomu traže posebnu genomsku validaciju.

BLASTP HSP polja i podesiva granica subjekata prate dokumentaciju alata. Pokrivenost je prikazana za pojedinačni HSP. [NCBI BLAST+ priručnik](https://www.ncbi.nlm.nih.gov/books/NBK279684/)

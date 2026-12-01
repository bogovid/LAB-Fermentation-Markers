# P05.2 — referentni dokazi i kalibracija

P05.1 sekvence sačuvane su punom dužinom i sa istim SHA256 vrednostima. Dodat je mali skup kvalifikovanih javnih kontrola. Sistematska pretraga literaturnih tragova uključila je svih 28 markera. Javni zapisi razlikovani su prema tome da li daju sekvencu, direktan strukturni dokaz ili test konkretnog biohemijskog ishoda. Povezanost publikacije sa genom i organizmom ne dokazuje da je testiran svaki reziduum kanonskog niza. Takvi zapisi ostaju označeni po obimu dokaza. Iz literature u uži panel uključeni su samo nizovi sa jednoznačnim poreklom, a izvori i odluke ostaju u registru.

## Prioritetne odluke

- **pox.** Eksperimentalni rad za Lp80 vezuje PoxB za AY458428 i AAS10156.1. P37063 pripada soju WCFS1. Izvori za različite Pox proteine i sojeve proveravaju se odvojeno. Nedostaje nezavisna grupa sa dokazom odgovarajuće reakcije. [Studija PoxB](https://doi.org/10.1128/JB.186.12.3749-3759.2004)
- **noxE.** Uključen je deponovani konstrukt 5VN0 koji formira vodu, zajedno sa terminalnim oznakama. Isključen je iz nezavisne evaluacije do razrešenja konstrukta. Radovi o H₂O₂-proizvođačima daju kandidatske tragove. Predikcija proizvoda ostaje blokirana. [PDB 5VN0](https://www.rcsb.org/structure/5VN0) · [Eksperimentalni rad za H₂O₂](https://pubmed.ncbi.nlm.nih.gov/7765479/)
- **npr.** P37062.2 i 2NPX ostaju jedna grupa za procenu nezavisnosti. Novi konstrukt Nox pruža diferencijalni kontrast. Još nedostaje drugi eksperimentalno potvrđeni nezavisni Npr. [PDB 2NPX](https://www.rcsb.org/structure/2NPX)
- **adh.** P25437 je zinc-MDR pozitivan na nivou porodice i diferencijalni za specifičnu glutationsku reakciju. Tačan ispitivani konstrukt za kinetički rad nije rekonstruisan. Na nivou porodice konflikt iz P05.1 razrešen je preciziranjem cilja, dok P0A9S1 i 1ZK4 ostaju nerešene kontrole na osnovnom pragu. [Kinetička studija](https://pubmed.ncbi.nlm.nih.gov/10978156/)
- **alsD.** Dodata je eksperimentalna struktura 4RJJ kao diferencijalni kontrast za uzvodni AlsS. Potrebne su bliske diferencijalne sekvence sa direktnim testovima supstrata. [PDB 4RJJ](https://www.rcsb.org/structure/4RJJ)
- **pgm.** Odvojeni su dPGM sa PF00300 i EC 5.4.2.11 i iPGM sa PF01676 i PF06415 i EC 5.4.2.12. Dodat je iPGM entitet 1EJJ. Pravila su odvojena po arhitekturi, uz još nepotpunu kalibraciju unutar svake porodice. [PDB 1EJJ](https://www.rcsb.org/structure/1EJJ)

## Kalibracija

Uključeni su identitet, E-vrednost, pokrivenost obe strane pojedinačnog HSP, razlika bit skora, GA arhitektura, opseg dužina referenci i uslov za parcijalne ili konfliktne dokaze. Per-marker kriterijumi sadrže očekivani diskriminator reakcije. Katalitičke rezidue nisu operacionalizovane bez kvalifikovanog pozicionog mapiranja. Dužinski opsezi služe pregledu fragmenata. Odvojeni kriterijumi za porodice jasno označavaju prototipske pragove.

Tačne AA kopije i povezane grupe pri najmanje 90% identiteta i 80% obostrane pokrivenosti izostavljane su zajedno. Sačuvane su i veze zajedničkog porekla konstrukata. Pri izostavljanju grupe proračun koristi samo ostale kvalifikovane eksperimentalne kontrole. Pri labavijem i strožem pragu identitet se menja za pet procentnih poena, obostrana pokrivenost za 0,05, bit razlika za pet i E-vrednost za jedan red veličine. Za panele bez dovoljnih kontrola prikazana je deskriptivna osetljivost referentnih poziva na nivou porodice. Ona ne meri prediktivnu tačnost.

Za `adhE` je rezultat 10/10 na sva tri praga, sa statusom READY za fuzionu arhitekturu. Za `adh` je 6/8 uz dva nerešena slučaja na osnovnom i labavijem pragu. Stroži prag daje 4/8 i četiri nerešena slučaja. Test specifičnih reakcija nije bio izvodljiv za 28 markera prema traženom minimumu nezavisnih grupa. Za sada nema promocija u E1 ili E2.

## Završni obim

Paket obuhvata 151 referentno članstvo, 121 jedinstvenu AA sekvencu i 28 pojedinačnih panela. Dodata su tri različita deponovana AA niza sa ukupno šest članstava. Proračun je dao 549 BLASTP HSP i 246 Pfam GA pogodaka. Spremnost za porodice je 1 READY i 27 CONDITIONAL. Spremnost za specifičnu funkciju je 27 CONDITIONAL i 1 BLOCKED.

Za PoxB iz Lp80 potvrđen je accession, a puni AAS10156.1 nije preuzet kroz dostupne NCBI, ENA i UniProt pristupe. Panel zato zadržava jedan računarski kvalifikovan Pox pozitivan iz P05.1. Ograničeni broj dodatih sekvenci odražava dostupnost potpunih nizova i proverljivost veze sa konkretnim eksperimentom. Kalibracija nezavisnih skupova po svakoj relevantnoj porodici ostaje nedovršena. Sistematska literaturna pretraga ostavila je trag po markeru u `logs/marker_evidence_searches.tsv`.

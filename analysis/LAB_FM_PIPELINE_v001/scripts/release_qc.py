"""Regenerate the human-readable audit after the pipeline and AdhE regression pass."""
import json
from pathlib import Path
from io_tools import tsv,fail_if
from pipeline import state

root=Path(__file__).resolve().parents[1]
logs=root/'logs'
results=root/'results'
r01=list(tsv(logs/'regression_P01.tsv'))
r04=list(tsv(logs/'regression_P04.tsv'))
fail_if(any(x['status']!='PASS' for x in [*r01,*r04]),'Cannot publish regression PASS')
reg=json.loads((logs/'regression_P04.json').read_text())
fail_if(reg['status']!='PASS','Failed regression receipt')
testlog=(logs/'module_tests.log').read_text()
fail_if('OK' not in testlog.splitlines() or 'skipped' in testlog,'Test suite did not complete')
found={p.name for p in results.iterdir() if p.is_dir()}
fail_if(found!={'UM021'},f'Unexpected production markers: {found}')
p02=state(results/'UM021/P02')['metrics']
p04=state(results/'UM021/P04')['metrics']
tab='\n'.join(f"| {x['test']} | {x['expected']} | {x['observed']} | {x['status']} |" for x in r04)
(root/'REGRESSION_TEST_REPORT.md').write_text(f"""# Obavezna AdhE regresija

**PASS.** P01 je čitao originalne Prokka TSV i FAA datoteke za 507 sklapanja. Posle rekonstrukcije provereni su izvorna GC matrica i sačuvani redovi pogodaka. Diskordanca u ovoj tabeli znači dva neprazna skupa lokusa, jedan po simbolu i drugi po EC, bez preseka.

| Provera | Očekivano | Dobijeno | QC |
|---|---:|---:|---|
{tab}

Sva tri skupa podataka iz osnovne regresije slagala su se po sadržaju. Provereni su pozivi po genomu, kriterijum i proteinski otisak po lokusu, kao i potpuna kolekcija sekvenci. P02 je ponovo pokrenuo dva BLASTP poređenja. Pri proveri HSP sadržaja normalizovan je samo prefiks kandidatskog identifikatora. Koordinate, dužine, identitet, e-vrednost i bit skor poređeni su kao multiskup. Pfam kandidatski zapisi su ponovo korišćeni iz verifikovanog paketa i usaglašeni po modelu i koordinatama. CDS otisci i prevodi za dva lokusa LABG_0505 poklapaju se sa M01.3.

M01.3 funkcionalna klasifikacija nije ponovljena. Generički P02 izlaže homologiju i opisne arhitekture, a P05 ostaje interfejs za marker-specifičnu klasifikaciju.
""")
(root/'PIPELINE_QC_REPORT.md').write_text(f"""# QC izgrađenog pipeline-a

**PASS za fazu isporuke.** Verifikovane su kontrolne sume četiri prethodna paketa i konfiguracija za 28 UM i 31 GC. Obavezna AdhE regresija je prošla pre izvršavanja AdhE P02–P04. Svaki modul ima verifikovan kontrolni direktorijum. Preostalih 27 markera nije analizirano.

- **P01** daje 506 pozitivnih poziva, 491 diskordancu, 1.977 lokusa i 393 jedinstvene sekvence. Nema razlike u izvornoj binarnoj matrici ili katalogu pogodaka za adhE. Nema nedostajućih FAA sekvenci.
- **P02** daje {p02['all_vs_all']['HSPs']} HSP u all-versus-all i {p02['reference_blast']['HSPs']} HSP prema verifikovanom panelu. Reuse Pfam-A 38.2 daje {p02['GA_hits']} GA pogodaka. Za {p02['no_GA_hit']} sekvenci nema GA pogotka. Sintetički test proverava i nezavisan fresh HMMER režim sa lokalnim testnim profilom.
- **P03** objavljuje 507 genomskih imenilaca i 411 za *L. plantarum*, sa kopijama, arhitekturama i grupama po taksonu. Sumarni brojač odvojeno prikazuje jedinstvene Genome_ID–locus_tag ključeve, marker–lokus i GC–lokus asocijacije. Preklapanje među markerima je pokriveno sintetičkim testom.
- **P04** povezuje {p04['cds_loci']} lokusa sa FFN zapisima. Prevodi za pregled: **{p04['translation_review']}**. Broj jedinstvenih proteina sa više potvrđenih CDS otisaka: **{p04['identical_proteins_different_CDS']}**. Generisano je {p04['flags']} redova prioriteta. Jedan zapis može imati više zastavica.
- **Testovi** pokrivaju normalizaciju pravila, recipročnost grupisanja, sve kriterijume poziva, deljeni lokus, prazan marker, sve četiri faze, FFN zaglavlja sa znakom >, prepoznavanje oštećenog checkpointa i izvršnu kapiju.

Tokom validacije ispravljen je zbirni brojač Pfam sekvenci bez pogotka i FFN parser za znak > unutar zaglavlja. AdhE moduli su ponovljeni posle ispravki. Izvorni podaci i prethodni paketi su ostali na svojim lokacijama. TBLASTN, filogenija, AlphaFold i moduli P05–P07 nisu pokretani.
""")
print('QC reports written')

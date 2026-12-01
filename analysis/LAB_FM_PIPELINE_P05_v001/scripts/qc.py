from collections import Counter,defaultdict
from common import *

registry=list(tsv(ROOT/'REFERENCE_EVIDENCE_REGISTER.tsv'))
seqs=[r for r in registry if r['panel_state']=='sequence_verified']
archs={(r['marker_id'],r['reference_id']):r for r in tsv(ROOT/'config/reference_pfam_architectures.tsv')}
assert len(archs)==len(seqs)
expect={'PDB_1TRE_1':{'PF00121'},'P0A858':{'PF00121'},'P62707':{'PF00300'},'P37689':{'PF01676'},'P0A6A3':{'PF00871'},'PDB_1G99_1':{'PF00871'},
        'P37063':{'PF02776','PF00205','PF02775'},'P07003':{'PF02776','PF00205','PF02775'},
        'LABG0492_01875':{'PF02776','PF00205','PF02775'},'LABG0489_01800':{'PF03306'},'A2RIB7':{'PF07992','PF00070','PF02852'}}
for r in seqs:
    key=r['marker_id'],r['reference_id']
    a=archs[key]
    models={x.split('.')[0] for x in a['ordered_domains'].split(';')}
    assert a['sha256']==r['sha256'] and expect.get(r['reference_id'],set())<=models
whole=list(tsv(ROOT/'ALL28_EVIDENCE_SYNTHESIS.tsv'))
dedup=list(tsv(ROOT/'ALL28_DEDUPLICATED_PRIORITIES.tsv'))
counts=Counter(x['case_level'] for x in dedup)
source={p.stem.removeprefix('ALL28_'):list(tsv(p)) for p in PROD.glob('ALL28_*.tsv')}
run={(r['marker_id'],r['scope']):r for r in whole}
for r in source['MARKER_SUMMARY']:
    x=run[r['marker_id'],'all']
    for a,b in [('positive','positive'),('negative','nondetections'),('candidate_loci','loci'),('unique_sequences','unique_AA'),
                ('architectures','architectures'),('different_CDS_same_AA','multiple_CDS_same_AA'),('priority_rows','global_flag_rows')]:
        assert r[a]==x[b],(r['marker_id'],a,r[a],x[b])
for r in source['LPLANTARUM_SUMMARY']:
    assert r['unique_sequences']==run[r['marker_id'],'L_plantarum']['unique_AA']
for r in source['SEQUENCE_DIVERSITY']:
    assert r['unique_sequences']==run[r['marker_id'],'all']['unique_AA']
assert len(source['CDS_AA_DIVERSITY'])==sum(int(r['unique_AA']) for r in whole if r['scope']=='all')
assert len(source['NONDETECTIONS'])==sum(int(r['nondetections']) for r in whole if r['scope']=='all')
assert len(whole)==84 and len(list(tsv(ROOT/'ALL28_MARKER_RANKINGS.tsv')))==588
assert len(list(tsv(ROOT/'MARKER_BIOCHEMICAL_CONFIG.tsv')))==28==len(list(tsv(ROOT/'MARKER_FAMILY_CONFIG.tsv')))
assert len(list(tsv(ROOT/'config/shared_loci.tsv')))==1001
assert (ROOT/'logs/adhE_regression.log').read_text().rstrip().endswith('PASS exact M01.3 primary sequence classifications')
top=Counter(r['evidence'] for r in seqs)
neg_lp=sum(int(r['nondetections']) for r in whole if r['scope']=='L_plantarum')
mflag=sum(int(r['distinct_flags'])>1 for r in dedup)
nunique=len({r['sha256'] for r in seqs})
shared_unique=Counter()
for level in counts:
    keys={r['case_key'] if level!='sequence' else r['case_key'].split('_',1)[1] for r in dedup if r['case_level']==level}
    shared_unique[level]=len(keys)
members=[dict(case_level=k,marker_scoped_keys=v,cross_marker_keys=shared_unique[k]) for k,v in sorted(counts.items())]
dump('config/priority_key_counts.tsv',members)
(ROOT/'P05_QC_REPORT.md').write_text(f'''# P05 · QC izveštaj

**PASS za sintezu, infrastrukturu i integritet referentnih snimaka.** Biološko puštanje novih klasifikacija ostaje otvoreno. Provereni su manifesti tri polazna paketa i svih 112 modularnih checkpointova. Dodatni M01.1 i M01.2 ulazi provereni su pre M01.3 regresije.

## Globalna sinteza

- Upotrebljeno je svih deset ALL28 tabela. Provereni su imenioci, pozitivni i negativni pozivi, kandidatski lokusi, jedinstvene sekvence, arhitekture, CDS/AA i prioritetni brojevi.
- **30.584 reda zastavica** objedinjeno je u **{format(len(dedup),',').replace(',','.')} marker-specifičnih ključeva**, sa **{format(mflag,',').replace(',','.')}** slučajeva sa više različitih zastavica. Zasebni brojevi su {format(counts['genome'],',').replace(',','.')} genomskih, {format(counts['locus'],',').replace(',','.')} lokusnih i {format(counts['sequence'],',').replace(',','.')} sekvencijskih ključeva. Ti nivoi se preklapaju. Dodatna tabela navodi jedinstvene ključeve preko svih markera.
- Potvrđeno je **1.001 deljenih lokusa adhE/adh**. Odvojeno je 411 L. plantarum sklapanja. U izvornom panelu imaju {neg_lp} nedetekcija, dok je u celoj kolekciji evidentirano 206. M01.3 nedetekcija fuzione porodice koristi drugi kriterijum i drugi ishod.
- Pox je prvi po broju AA sekvenci (432 ukupno, 334 u L. plantarum). NoxE i Npr dele vrh po potpisima sa GA pogotkom (po 24 globalno, po 14 u L. plantarum). AdhE ima 491 diskordancu sa oba neprazna skupa bez preseka (411 u L. plantarum). Pgm ima 501 sklapanje sa više kandidatskih lokusa. Pfl i pox imaju po 22 izvorne nedetekcije.

## Referentni paneli i ograničenja

Pripremljeno je devet početnih panela sa **{len(seqs)} marker–referenca asocijacija** i **{nunique} različita puna AA zapisa**. Po asocijaciji, {sum(v for k,v in top.items() if k.startswith('experimental_'))} je povezano sa nekim eksperimentalnim dokazom, {top['computational']} nosi računarsku anotaciju, a {top['historical_local']} su istorijski kohortni upiti. Pfam-A 38.2 GA ponovljen je samo za {nunique} različita referentna niza. Provereni su očekivani modeli za spoljne reference i istorijske upite. GpmA ima PF00300, a GpmI PF01676/PF06415. Pox P37063 i diferencijalni P07003 dele ThDP profilni raspored. Tu je neophodan reakciono specifičan dokaz.

Četiri eksperimetalna literaturna kandidata ostaju u registru bez pribavljene pune sekvence. U npr panelu je samo potvrđen diferencijalni NoxE niz. U alsD panelu je istorijski lokalni upit i dve spoljne literaturne mogućnosti bez punih nizova. NoxE i Pox dokumentuju vezu vrste i reakcije, uz oprez pri povezivanju tačnog konstrukta. Potencijalni noviji EC/KO opsezi ostaju odvojeni od reprodukovanog kataloga. Devetnaest markera ima biološku i porodičnu konfiguraciju i planirane kontrole, uz planiranje panela. Nove granice klasifikacije nisu kalibrisane.

M01.3 reprodukuje 96 AdhE-like, 78 ALDH-like, 130 ADH-like, 13 potencijalno nepotpunih i 76 nerešenih jedinstvenih sekvenci. Masovne proteomske ili genomske pretrage, filogenija i AlphaFold nisu pokretani.
'''.replace('eksperimetalna','eksperimentalna'))
print('PASS all P05 package checks',len(seqs),nunique,counts,shared_unique)

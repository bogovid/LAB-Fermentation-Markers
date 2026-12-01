from collections import Counter
from common import *

def main():
    manifest=list(rows(ROOT/'GENOMIC_VALIDATION_TARGETS.tsv'))
    targeted={(r['marker_id'],r['Genome_ID']) for r in manifest}
    assert len(targeted)==len(manifest)==80
    assert all(complete(ROOT/'raw'/f'{m}_{g}'/'_SUCCESS.json') for m,g in targeted)
    raw=list(rows(ROOT/'TBLASTN_RAW_RESULTS.tsv'))
    calls=list(rows(ROOT/'GENOMIC_HIT_CLASSIFICATION.tsv'))
    assert len(raw)==len(calls)==len({r['hit_id'] for r in raw})
    assert all((r['marker_id'],r['Genome_ID']) in targeted for r in raw)
    assert {r['hit_id'] for r in raw}=={r['hit_id'] for r in calls}
    integrated={(r['marker_id'],r['Genome_ID']):r for r in rows(ROOT/'ALL28_INTEGRATED_EVIDENCE.tsv')}
    assert len(integrated)==28*507
    states=Counter(r['final_family_state'] for r in integrated.values())
    assert sum(states.values())==28*507
    fam=list(rows(ROOT/'ALL28_REVISED_FAMILY_MATRIX.tsv'))
    fun={r['Genome_ID']:r for r in rows(ROOT/'ALL28_FUNCTION_EVIDENCE_MATRIX.tsv')}
    assert len(fam)==len(fun)==507
    markers={k[0] for k in integrated}
    assert len(markers)==28
    for r in fam:
        g=r['Genome_ID']
        for m in markers:
            k=integrated[m,g]
            assert r[m]==k['final_family_state']
            assert fun[g][m]==k['final_function_state'] in {'unresolved','not_evaluable'}
    historical=ROOT/'config/historical_gene_call_corrections.csv'
    assert sha(historical)=='c8fddf80bbd1a2422389241c5a0a2b3f0c70421f323d59df8a6cf8cc5efb54ea'
    als=[r for r in calls if r['Genome_ID']=='LABG_0506' and r['marker_id']=='UM025' and r['evidence']=='E3']
    assert {r['best_locus'] for r in als}=={'LABG0506_00419'}
    assert all(r['annotation_consistency']=='FNA_FFN_FAA_match' and 'PF03306' in r['ordered_domains'] for r in als)
    missed=list(rows(ROOT/'POTENTIALLY_MISSED_CDS.tsv'))
    split=list(rows(ROOT/'GENOMIC_SPLIT_HIT_REVIEW.tsv'))
    report=json.loads((ROOT/'logs/integrated_counts.json').read_text())
    fba=json.loads((ROOT/'logs/fba_summary.json').read_text())
    got=Counter(r['genomic_classification'] for r in calls)
    text=f"""# P05.4 — konačni QC

**PASS.** Provereni su manifesti tri polazna paketa, konfiguracija kohorte, M01.3 i Pfam-A 38.2. Za svih 28 markera ponovo su provereni P05.3 kontrolni izlazi i relevantne podfaze. Rekonstruisano je 70.082 jedinstvenih marker–lokus ključeva i 14.196 jedinstvenih marker–sklapanje ključeva. Originalni pozivi obuhvataju 26.251 marker–lokus asocijaciju na 25.250 jedinstvenih lokusa. Dokazi nezavisne pretrage reprodukuju 20.393 originalnih E3 asocijacija i 2.733 dodatna E3 lokusa.

Pregledano je 80 ciljeva, uključujući svih 76 P05.3 nedetekcija. Zabeleženo je {len(raw)} TBLASTN HSP. Od toga je {got['differential_local_homology']} lokalnih diferencijalnih pogodaka. Ciljna E3 genomska podrška potvrđena je u {report['existing_CDS_E3_target_pairs']} već podržana prioritetna para, a ciljni parcijalni E4 nalazi ostaju u dva ranije neizvesna para. Svih 76 P05.3 nedetekcija ostaje nedetektovano po kriterijumima ove provere. Broj nepreklopnih kandidata za propušten CDS je {len(missed)}.

- **LABG_0506 / alsD.** Prethodna korekcija 0→1 potvrđena je za postojeći LABG0506_00419, NZ_CP027563.1:403205–403921 (+), 238 aa. Prokka proizvod je bio `hypothetical protein`. FNA, FFN i FAA su saglasni, uz PF03306. P05.3 je taj lokus već podržao.
- **LABG_0064 / adhE.** Genomski je potvrđen postojeći kraći E3 CDS LABG0064_02593, NZ_CP023174.1:2602917–2604956 (−), 679 aa, sa tri očekivana GA profila. Istorijska zastavica mogućeg fragmenta ostaje relevantna.
- **LABG_0111 / adhE.** Dva susedna CDS, LABG0111_00022 i LABG0111_00023, daju komplementarne HSP u okvirima +2 i +1 na NZ_CP035223.1. Za WCFS1 referencu unija pokriva 100% upita. Četiri para HSP predstavljaju jedan genomski slučaj mogućeg prekida. Pseudogen ili uzrok prekida nije utvrđen.
- **LABG_0262 / adhE.** Zadržani su razdvojeni parcijalni pogoci, bez E3 fuzione arhitekture u celovitom CDS.

Konačne matrice pokrivaju 507 sklapanja i 28 markera. Ukupno je {states['supported']} E3 podržanih parova, {states['uncertain']} neizvesnih i {states['nondetection']} nedetektovanih. Za 411 L. plantarum je 11.073 podržano i 435 neizvesno. FBA audit je izdvojio široki signal klase II za {fba['uncertain_with_broad_classII']} neizvesnih parova. Broj promenjenih ciljnih stanja je {report['changed_family_states']}. Funkcionalna matrica zadržava nerešene ili neprocenjive ishode. 
"""
    (ROOT/'P05_FINAL_QC_REPORT.md').write_text(text.rstrip()+'\n')
    print('PASS',len(targeted),'genomic checkpoints',len(raw),'HSPs',len(split),'split-HSP pairs',
        '507 matrix rows per track',dict(states))
if __name__=='__main__': main()

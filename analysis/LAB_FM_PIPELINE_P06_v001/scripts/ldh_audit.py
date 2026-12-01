from collections import Counter
from common import *
from diversity import P

def main():
    sa=HOME/'LAB_LDH_structural_atlas/SA1_unique_protein_inventory_v001'
    tr=HOME/'LAB_LDH_phylogeny_pilot/phase2c3_alt332_phylogeny_v001'
    jscs=HOME/'LAB_JSCS_MASTER_EVIDENCE_v001'
    source=sa/'SA1_COHORT_MEMBERSHIP.tsv'
    item=next(r for r in rows(sa/'SA1_OUTPUT_MANIFEST_SHA256.tsv') if r['path']==source.name)
    assert sha(source)==item['sha256']
    tree=tr/'ALT332_core.treefile'
    item=next(r for r in rows(tr/'output_manifest_sha256.tsv') if Path(r['path']).name==tree.name)
    assert sha(tree)==item['sha256']
    claims=jscs/'01_MASTER_EVIDENCE/MASTER_RESULTS_REGISTER.tsv'
    expected=next(r for r in rows(jscs/'OUTPUT_SHA256.tsv') if r['file']==str(claims.relative_to(jscs)))
    assert sha(claims)==expected['sha256']
    registry=claims.read_text()
    assert 'ALT332' in registry and 'SA1' in registry
    legacy={(r['stable_protein_id'],r['parent_protein_sha256']) for r in rows(source)}
    alt={(r['stable_protein_id'],r['parent_protein_sha256']) for r in rows(source) if r['cohort']=='ALT332'}
    current=list(rows(P/'ALL28_CANDIDATE_CLASSIFICATION.tsv'))
    report=[]
    for m in ('UM011','UM012'):
        now={(r['Protein_ID'],r['Protein_SHA256']) for r in current if r['marker_id']==m and r['evidence']=='E3'}
        report.append(dict(marker_id=m,current_E3_loci=len(now),exact_matching_JSCS_SA1=len(now&legacy),
            exact_matching_ALT332=len(now&alt),outside_exact_JSCS_SA1=len(now-legacy),
            SA1_manifest=str(sa/'SA1_OUTPUT_MANIFEST_SHA256.tsv'),ALT332_tree_sha256=sha(tree),
            status='existing_tree_retained_for_archived_scope; no P06 LDH tree scheduled'))
    tsv(ROOT/'LDH_REUSE_AUDIT.tsv',list(report[0]),report)
    print('PASS verified archived LDH sources',[(r['marker_id'],r['exact_matching_JSCS_SA1'],r['exact_matching_ALT332']) for r in report])
if __name__=='__main__': main()

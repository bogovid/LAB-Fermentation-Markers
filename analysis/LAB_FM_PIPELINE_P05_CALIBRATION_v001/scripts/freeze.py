from collections import Counter
from common import *

readiness={r['marker_id']:r for r in tsv(ROOT/'ALL28_DUAL_READINESS.tsv')}
frozen=[ROOT/'ALL28_FINAL_REFERENCE_METADATA.tsv',ROOT/'ALL28_FINAL_REFERENCE_SEQUENCES.faa',
        ROOT/'ALL28_FAMILY_CRITERIA.tsv',ROOT/'ALL28_FUNCTION_CRITERIA.tsv',
        ROOT/'ALL28_DUAL_READINESS.tsv',*sorted((ROOT/'config').glob('*.tsv')),
        *sorted((ROOT/'panels').glob('*.faa'))]
require(len(readiness)==28 and sum(p.parent.name=='panels' for p in frozen)==28,'freeze marker coverage')
dump('FROZEN_REFERENCE_MANIFEST.tsv',
     (dict(version='P05.2-v001', path=p.relative_to(ROOT), sha256=sha(p), bytes=p.stat().st_size,
           marker_id=p.stem if p.parent.name=='panels' else 'ALL28',
           family_readiness=readiness.get(p.stem,{}).get('FAMILY_DETECTION_READINESS','see_ALL28_DUAL_READINESS'),
           function_readiness=readiness.get(p.stem,{}).get('SPECIFIC_FUNCTION_READINESS','see_ALL28_DUAL_READINESS'))
      for p in frozen))
print('Frozen files:',len(frozen))

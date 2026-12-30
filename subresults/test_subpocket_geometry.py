"""Small deterministic checks independent of biological data."""
import numpy as np
from analyze_BTRC_subpocket_conservation import mask,overlap,pack,unpack,select_pairs,IDS
x=np.array([[-20,0,20],[0,-2,10],[200,300,-400]])
assert np.array_equal(unpack(pack(x)),x)
a=mask(np.array([[0.,0.,0.]]),np.array([3.]),.75)
assert overlap(a,a)==(1.,1.,1.)
b=mask(np.array([[20.,20.,20.]]),np.array([3.]),.75)
assert overlap(a,b)==(0.,0.,0.)
c=mask(np.array([[1.,0.,0.]]),np.array([3.]),.75)
assert 0<overlap(a,c)[0]<1
rows=[]
for i in IDS:
    for j in (101,102,103):
        good=IDS.index(i)==j-101
        rows.append(dict(ref_pocket=i,target_pocket=j,alpha_Jaccard=1. if good else 0.,lining_recall=1. if good else 0.,mapping_coverage=1.,score=1. if good else 0.))
assert select_pairs(rows,.25,.5)=={1:101,5:102,11:103}
assert select_pairs(rows,.25,.5,.8)=={1:101,5:102,11:103}
for r in rows:
    if r['ref_pocket']==11:r['mapping_coverage']=.5
assert 11 not in select_pairs(rows,.25,.5)
print('PASS: signed grid encoding, same/disjoint/shifted masks, one-to-one assignment and missing-mapping exclusion')

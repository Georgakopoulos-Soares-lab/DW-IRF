import numpy as np,pandas as pd
import score
class BW:
    def __init__(self,x):self.x=np.array(x)
score.array=lambda t,ch,a,b:t.x[a:b]
v=[BW([1,0,np.nan,4,5,6]),BW([2,3,4,5,np.nan,7]),BW([9,8,7,np.nan,5,4])]
loci=pd.DataFrame(dict(ir_id=['a','b'],left_start=[0,0],left_end=[2,2],right_start=[4,5],right_end=[6,6]))
arms=pd.DataFrame(dict(start=[0,4],end=[2,6]))
r,g=score.score_chrom(v,'c',6,loci,arms,2)
rr,gg=score.score_chrom(v,'c',6,loci,arms,6)
pd.testing.assert_frame_equal(r,rr);pd.testing.assert_frame_equal(g,gg)
a=r.query("ir_id=='a' and mode=='common_sites' and track=='primate17'").iloc[0]
assert (a.left_sum,a.left_n,a.right_sum,a.right_n,a.spacer_n)==(1.,2,6.,1,0)
assert np.isnan(a.spacer_sum)
a=g.query("mode=='common_sites' and track=='primate17' and region=='arms'").iloc[0]
assert (a.genomic_bp,a.scored_bp,a.score_sum)==(4,3,7.)
print('PASS: scored zero, common missing bases, overlap across loci and chunks, exact arm partition')

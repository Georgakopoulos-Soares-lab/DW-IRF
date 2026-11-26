from split_flanks import *
def s(q,z,t,e,strand='-'):return Segment(10000,q,z,strand,'chr9',t,e,z-q,z-q,60)
a=s(0,3700,8000,11700);b=s(3600,5700,6000,8100);c=s(5700,9400,2300,6000)
assert compatible(a,b) and compatible(b,c) and not compatible(c,b)
assert not compatible(a,s(4000,9800,18000,24000))
assert not compatible(a,s(4000,9900,6000,8000,'+'))
p,too_many=placements([a,b,c]);assert not too_many and max(v for _,v in p)==.94
print('PASS: reverse chain ordering, overlap union, strand and target jump exclusions')

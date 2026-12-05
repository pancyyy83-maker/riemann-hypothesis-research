"""Exact rational scalar certificates for the accompanying proof draft.

Python standard library only. This checks finite inequalities and partitions;
the analytic moment extension is proved separately in the Markdown draft.
"""
from fractions import Fraction as F
from math import comb
from itertools import combinations

B=F('0.874468'); b=F('0.09179235229895')
ell=4*(F(11,12)-B); t=F('4.494'); kc=F('0.748936616')
ly=(1+b-ell)/2; lx=(1-b-ell)/2; h=(1+b+3*ell)/2
C0=-F(1,4)+b/6+5*ell/4
cw=(t-1)/(6*t)

def const(a): return {(0,0):F(a)}
def add(*args):
    r={}
    for p in args:
        for ij,v in p.items():r[ij]=r.get(ij,F(0))+v
    return {ij:v for ij,v in r.items() if v}
def scale(a,p):return {ij:a*v for ij,v in p.items() if a*v}
def mul(p,q):
    r={}
    for (i,j),v in p.items():
        for (k,l),w in q.items():r[i+k,j+l]=r.get((i+k,j+l),F(0))+v*w
    return {ij:v for ij,v in r.items() if v}

d={(1,0):F(1)};x={(0,1):F(1)};one=const(1)
ck=1/(3*kc)
DD=add(const(3),scale(-(1+2*ck),x))
PP=mul(add(const(2),scale(-2*ck,x)),add(one,scale(-1,x)))
AA=add(const(F(5,6)),scale(-1,d))
JJ=add(mul(AA,DD),mul(d,PP))
base=add(const(C0),scale(F(1,2),d),scale(ell+(h/2-ly)/t,mul(d,x)))
HE=add(scale(-2,mul(JJ,base)),scale(3*h/2,mul(JJ,d)),scale(-3*h/4,mul(mul(AA,d),PP)))
amp=scale(1/(84*t-100),mul(d,add(scale(84*t,x),const(-50))))
HQ=add(HE,scale(cw*(2*ly-h),mul(JJ,amp)))

def bernstein(poly,box,nd=2,nx=3):
    da,db,xa,xb=box; powers={}
    for (i,j),v in poly.items():
        for k in range(i+1):
            for l in range(j+1):
                ij=(k,l)
                powers[ij]=powers.get(ij,F(0))+v*comb(i,k)*da**(i-k)*(db-da)**k*comb(j,l)*xa**(j-l)*(xb-xa)**l
    return [sum(v*F(comb(k,i),comb(nd,i))*F(comb(l,j),comb(nx,j))
                for (i,j),v in powers.items() if i<=k and j<=l)
            for k in range(nd+1) for l in range(nx+1)]

def box(*v):return tuple(F(a) for a in v)
critical=box('7/20','3/5','2/5','1/2')
leaves=[
 box('19/40','3/5','2/5','1/2'),
 box('147/320','19/40','39/80','1/2'),
 box('289/640','147/320','79/160','1/2'),
 box('71/160','289/640','79/160','1/2'),
 box('71/160','147/320','39/80','79/160'),
 box('71/160','19/40','19/40','39/80'),
 box('33/80','71/160','19/40','1/2'),
 box('33/80','19/40','9/20','19/40'),
 box('7/20','33/80','9/20','1/2'),
 box('7/20','19/40','2/5','9/20')]
complement=[
 (box('1/8','7/20','0','1/2'),[box('1/8','7/20','0','1/2')]),
 (box('3/5','5/6','0','1/2'),[box('3/5','5/6','0','1/2')]),
 (box('7/20','3/5','0','2/5'),[box('19/40','3/5','0','2/5'),box('7/20','19/40','0','2/5')])]

def partition(parent,children):
    da,db,xa,xb=parent
    for a,b,c,d in children:
        assert da<=a<b<=db and xa<=c<d<=xb
    for u,v in combinations(children,2):
        assert max(u[0],v[0])>=min(u[1],v[1]) or max(u[2],v[2])>=min(u[3],v[3])
    assert sum((b-a)*(d-c) for a,b,c,d in children)==(db-da)*(xb-xa)

partition(critical,leaves)
minimum=min(min(bernstein(HQ,q)) for q in leaves)
assert minimum==F(119700793131856499361352657,62036972279267328000000000000000)
assert minimum>F(19,10_000_000)
for parent,children in complement:
    partition(parent,children)
    assert all(min(bernstein(HE,q))>0 for q in children)
HG=add(HE,scale(F(1,250),JJ))  # 2 J (1/500-E).
all_boxes=leaves+[q for parent,children in complement for q in children]
assert all(min(bernstein(HG,q))>0 for q in all_boxes)

# The combined moment/contour gain is affine between these four m values.
mc=(t*cw+F(3,2))/(4+2*t*cw); m0=1-ly/h
assert F(3,8)<mc<m0<F(1,2)
for xx in [F(2,5),F(1,2)]:
    abar=(84*t*xx-50)/(84*t-100)
    ref=abar*cw*(1-2*m0)/2
    for mm in [F(3,8),mc,F(9,20),F(1,2)]:
        cap=min(cw*(1-2*mm),(4*mm-F(3,2))/t)
        star=0 if mm<m0 else F(1,2)
        assert abar*cap/2+(star-xx/t)*(mm-m0)>ref

# Auxiliary margins, with the accepted source's exact B* isolation.
assert (1+t/6)/2>F('0.87446830769355')
assert (1+kc)/2>F('0.87446830769355')
assert B<F('0.87446830769352')
assert lx>ell and ly-ell>11*b/6 and ell<F(1,5)
assert h<2*ly and ly<F(1,2)
assert ell/h>F(21,100) and ell/h<1/t
assert ell/(h-F(1,80))<F(11,50)
assert ell/(h-F(1,80))<1/t
assert 13*h/75-ly/2+F(1,50)<-F(1,20)
assert F(17,20)/t<F(21,100)
assert cw*(1-2*mc)<F(2,75)
assert F(57,100)<ly/h<F(59,100)
assert C0+(F(1,2)+3*ell/2)/50<-F(1,125)
assert ell*(F(1,2)+2*ell/h)-11*h/54<0
assert C0+(1-h)/16<-F(1,250)
assert F(21,100)*t-1+F(1,8)*(F(2,3)-F(21,100))==F(247,300000)>0
assert 2*F(2,5)*F(21,100)-1/(4*t)>F(1,36)
assert F(7,8)-B==F(133,250000)
print('PASS: 10 critical and 4 complementary rational Bernstein boxes; exact partitions verified.')
print('PASS: combined-gain kinks, prior moment/count premises and auxiliary geometry margins.')
print('PASS: global E<1/500 and the smaller-parameter-norm fallback margins.')
print('Candidate boundary:',B,'=',float(B))
print('Minimum positive critical Bernstein coefficient:',minimum)
print('This verifies the scalar certificate, not the analytic theorem by computation.')

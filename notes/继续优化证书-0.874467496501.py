"""Exact finite scalar certificates for the accompanying research proof draft.

Standard library only; no floating point is used in any asserted inequality.
This does not verify the analytic moment-extension lemma by computation.
"""
from fractions import Fraction as F
from math import comb
from itertools import combinations

def constant(v): return {(0, 0): F(v)}
def add(*polys):
    result = {}
    for poly in polys:
        for ij, value in poly.items():
            result[ij] = result.get(ij, F(0)) + value
    return {ij: v for ij, v in result.items() if v}
def scale(a, poly): return {ij: a*v for ij, v in poly.items() if a*v}
def mul(p, q):
    result = {}
    for (i,j), v in p.items():
        for (k,l), w in q.items():
            ij = (i+k,j+l)
            result[ij] = result.get(ij, F(0)) + v*w
    return {ij: v for ij, v in result.items() if v}
def dx(p): return {(i,j-1): j*v for (i,j),v in p.items() if j}
def box(*args): return tuple(F(v) for v in args)

def bernstein(poly, rect):
    nd = max(i for i,j in poly)
    nx = max(j for i,j in poly)
    da, db, xa, xb = rect
    powers = {}
    for (i,j),v in poly.items():
        for k in range(i+1):
            for l in range(j+1):
                ij = (k,l)
                term = v*comb(i,k)*da**(i-k)*(db-da)**k
                term *= comb(j,l)*xa**(j-l)*(xb-xa)**l
                powers[ij] = powers.get(ij,F(0)) + term
    return [sum(v*F(comb(k,i),comb(nd,i))*F(comb(l,j),comb(nx,j))
                for (i,j),v in powers.items() if i <= k and j <= l)
            for k in range(nd+1) for l in range(nx+1)]

def partition(parent, children):
    da,db,xa,xb = parent
    assert all(da <= a < b <= db and xa <= c < d <= xb
               for a,b,c,d in children)
    for u,v in combinations(children,2):
        assert (max(u[0],v[0]) >= min(u[1],v[1]) or
                max(u[2],v[2]) >= min(u[3],v[3]))
    assert sum((b-a)*(d-c) for a,b,c,d in children) == (db-da)*(xb-xa)

critical = box('7/20','3/5','2/5','1/2')
parents = [box('1/8','7/20','0','1/2'),
           box('3/5','5/6','0','1/2'),
           box('7/20','3/5','0','2/5')]
complements = [[parents[0]], [parents[1]],
               [box('19/40','3/5','0','2/5'),
                box('7/20','19/40','0','2/5')]]
for parent, children in zip(parents, complements): partition(parent,children)
partition(box('1/8','5/6','0','1/2'), [critical] + parents)

def certify(B, k, prior):
    # Each prior is established before this invocation's output is used.
    b = F('.0918014')
    ell = 4*(F(11,12)-B)
    t = 6*k
    lx,ly,h = (1-b-ell)/2, (1+b-ell)/2, (1+b+3*ell)/2
    C0 = -F(1,4)+b/6+5*ell/4
    cw = (t-1)/(6*t)
    assert F(13,18) <= k <= F(3,4)
    assert prior < (1+k)/2 and B < prior

    d,x = {(1,0):F(1)}, {(0,1):F(1)}
    ck = 1/(3*k)
    DD = add(constant(3), scale(-(1+2*ck),x))
    PP = mul(add(constant(2),scale(-2*ck,x)),
             add(constant(1),scale(-1,x)))
    AA = add(constant(F(5,6)),scale(-1,d))
    JJ = add(mul(AA,DD),mul(d,PP))
    # D>0, P>0, J>0 and 2J<=5 on the full rectangle.
    assert 3-(1+2*ck)/2 > 0 and 2-ck > 0
    base = add(constant(C0),scale(F(1,2),d),
               scale(ell+(h/2-ly)/t,mul(d,x)))
    HE = add(scale(-2,mul(JJ,base)),scale(3*h/2,mul(JJ,d)),
             scale(-3*h/4,mul(mul(AA,d),PP)))
    amp = scale(1/(84*t-100),mul(d,add(scale(84*t,x),constant(-50))))
    HQ = add(HE,scale(cw*(2*ly-h),mul(JJ,amp)))

    # dQ/dx = (HQ*J_x - HQ_x*J)/(2 J^2), positive on critical.
    NX = add(mul(HQ,dx(JJ)),scale(-1,mul(dx(HQ),JJ)))
    x_margin = min(bernstein(NX,critical))
    assert x_margin > 0
    edge = [sum(v/F(2)**j for (ii,j),v in HQ.items() if ii == i)
            for i in range(3)]
    assert max(i for i,j in HQ) == 2
    c2,c1,c0 = edge[2],edge[1],edge[0]
    discriminant_gap = 4*c2*c0-c1*c1
    assert c2 > 0 and discriminant_gap > 0
    h_margin = discriminant_gap/(4*c2)
    q_margin = h_margin/5
    claimed_margin = {F('.8744675'):F(2,10**9),
                      F('.87446749652'):F(2,10**11),
                      F('.874467496501'):F(2,10**13)}[B]
    assert q_margin > claimed_margin

    # Complementary comparisons use unamplified E, not Q.
    for children in complements:
        assert all(min(bernstein(HE,rect)) > 0 for rect in children)
    # Global E<1/500; partition critical into four equal delta strips.
    HG = add(HE,scale(F(1,250),JJ))
    strips = [(F(7,20)+F(i,16),F(7,20)+F(i+1,16),F(2,5),F(1,2))
              for i in range(4)]
    partition(critical,strips)
    global_boxes = strips + [r for group in complements for r in group]
    assert all(min(bernstein(HG,rect)) > 0 for rect in global_boxes)

    # Verify the sharp count upper bound used in the short-sum comparison.
    # The polynomial is 2J times ((1-2d/3-22dx/81)-R).
    count_gap = add(scale(F(2,3),mul(JJ,d)),
                    scale(-F(44,81),mul(mul(JJ,d),x)),
                    scale(-1,mul(mul(AA,d),PP)))
    assert all(min(bernstein(count_gap,rect)) > 0 for rect in global_boxes)

    # Combined gain: piecewise affine in m; affine in x at its kinks.
    mc = (t*cw+F(3,2))/(4+2*t*cw)
    m0 = 1-ly/h
    assert F(3,8) < mc < m0 < F(9,20) < F(1,2)
    for xx in (F(2,5),F(1,2)):
        abar = (84*t*xx-50)/(84*t-100)
        assert abar > 0
        ref = abar*cw*(1-2*m0)/2
        for mm in (F(3,8),mc,F(9,20),F(1,2)):
            cap = min(cw*(1-2*mm),(4*mm-F(3,2))/t)
            star = 0 if mm < m0 else F(1,2)
            assert abar*cap/2+(star-xx/t)*(mm-m0) > ref

    # All retained geometry is checked at each new parameter tuple.
    assert b > 0 and F(1,6) < ell < F(1,5) and B > F(437,500)
    assert lx > ell and ly-ell > 11*b/6
    assert t*ell > F(3,4)
    assert F(21,100) < ell/h < 1/t
    assert ell/h < F(2,9)  # Small-amplitude classes retain k_m=3/4.
    assert ell/(h-F(1,80)) < min(F(11,50),1/t)
    assert h < 2*ly and ly < F(1,2)
    assert F(57,100) < ly/h < F(59,100)
    assert 13*h/75-ly/2+F(1,50) < -F(1,20)
    assert F(17,20)/t < F(21,100)
    assert cw*(1-2*mc) < F(2,75)
    assert C0+(F(1,2)+3*ell/2)/50 < -F(1,125)
    assert ell*(F(1,2)+2*ell/h)-11*h/54 < 0
    assert C0+(1-h)/16 < -F(1,250)
    assert F(21,100)*t-1+F(1,8)*(F(2,3)-F(21,100)) > 0
    assert 2*F(2,5)*F(21,100)-1/(4*t) > F(1,36)
    # Ideal-count gain relative to N for d>=7/20, x<=1/2.
    short_coefficient = F(43,1620)+F(17,40)*(1/t-F(2,9))
    assert short_coefficient > 0 and F(1,6)-short_coefficient/2 > 0
    short_gap = F(7,20)*(F(1,6)-short_coefficient/2)-F(3,80)
    assert h*short_gap > F(1,500)
    assert short_gap < F(7,120) < F(1,5)
    # Near-h and smaller-d comparisons, slopes, and gamma upper bound.
    assert F(1,500)-F(1,5)/80 == -F(1,2000)
    assert F(1,5)-F(3,10)/t*F(5,8)-F(1,250) > F(3,20)
    assert F(3,5)*F(2,75)/4 == F(1,250)
    print('PASS: B=',B,' k_m=k_c=',k)
    print('  exact positive Q margin:',q_margin)
    print('  Q <',float(-q_margin),' (decimal for display only)')
    print('  monotone-x quadratic, 4 complement boxes, 8 global boxes, all auxiliaries')
    return B

def isolate_model_endpoint():
    # Separate algebraic statement: no claim that the limiting boundary is attained.
    def uadd(*polys):
        out = [F(0)]*max(map(len,polys))
        for p in polys:
            for i,v in enumerate(p): out[i] += v
        while len(out)>1 and not out[-1]: out.pop()
        return out
    def uscale(a,p): return [a*v for v in p]
    def umul(p,q):
        out = [F(0)]*(len(p)+len(q)-1)
        for i,v in enumerate(p):
            for j,w in enumerate(q): out[i+j] += v*w
        return out
    def interval_mul(p,q):
        terms = [a*b for a in p for b in q]
        return min(terms),max(terms)
    def interval_eval(p,v):
        out = (F(0),F(0))
        for a in reversed(p):
            out = interval_mul(out,v)
            out = out[0]+a,out[1]+a
        return out
    P = list(map(F,[-334400,-506420,4106021,-3239236,615108]))
    n = list(map(F,[7600,-5035,-36320,22060]))
    z = list(map(F,[4560,-5201,-16554,10992]))
    nn,nz,zz = umul(n,n),umul(n,z),umul(z,z)
    # Exact polynomial identities for the two fixed-point equations.
    lhs = uadd(umul([27,24],nn),uscale(-1,umul([60,32],nz)),umul([25,-30],zz))
    assert lhs == umul([0,10],umul([-5,6],umul([9,8],P)))
    lhs = uadd(umul([-600,1587,-702],nn),umul([1840,-5029,2310],nz),
               umul([-1400,3940,-1880],zz))
    assert lhs == uscale(-1,umul([0,10],umul([-5,6],umul([200,-529,234],P))))
    lo = F('.45053392487884345250332832190032154512')
    hi = F('.45053392487884345250332832190032154513')
    assert interval_eval(P,(lo,lo))[1] < 0 < interval_eval(P,(hi,hi))[0]
    assert 2460432*F('.45')**3-9717708*F('.46')**2+8212042*F('.45')-506420 > 0
    nv,zv = interval_eval(n,(lo,hi)),interval_eval(z,(lo,hi))
    assert zv[1] < 0
    ell = interval_mul(nv,(1/zv[1],1/zv[0]))
    assert 2*(27+24*hi)*ell[1]-(60+32*lo) < 0
    boundary = (F(11,12)-ell[1]/4,F(11,12)-ell[0]/4)
    assert F('.87446749650084027305624981181968') < boundary[0]
    assert boundary[1] < F('.87446749650084027305624981181970')
    assert 0 < F('.874467496501')-boundary[1]
    assert F('.874467496501')-boundary[0] < F(2,10**13)
    print('PASS: isolated algebraic model endpoint; final rational bound lies <2e-13 above it.')

if __name__ == '__main__':
    # Accepted input: B*<0.87446830769355. No output licenses its own input.
    prior = F('.87446830769355')
    stages = [('.8744675','.748936616'),
              ('.87446749652','.7489350000001'),
              ('.874467496501','.7489349930400001')]
    for Btext,ktext in stages:
        prior = certify(F(Btext),F(ktext),prior)
    assert prior == F(874467496501,10**12)
    print('PASS: three finite steps and their strict antecedent inequalities.')
    isolate_model_endpoint()
    print('Scope: exact scalar certificates for a research proof draft; analytic lemmas are separate.')

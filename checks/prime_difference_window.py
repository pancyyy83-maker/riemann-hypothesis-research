from array import array
from decimal import Decimal as D, getcontext
from math import isqrt

getcontext().prec = 48
N = 10**6
SCALE = 10**16
Q = D(SCALE)

def reps(a, b, c):
    discr = 4*a*c - b*b
    count = array('i', [0]) * (N+1)
    cap = isqrt(4*a*N // discr)
    for v in range(-cap, cap+1):
        rad = isqrt(4*a*N - discr*v*v)
        lo, hi = -((rad+b*v)//(2*a)), (rad-b*v)//(2*a)
        for u in range(lo, hi+1):
            count[a*u*u+b*u*v+c*v*v] += 1
    return count

def class_traces():
    c0, c2 = reps(1,1,10), reps(3,3,4)
    return [(u-v)//2 for u,v in zip(c0,c2)]

def sieve():
    prime = bytearray([1]) * (N+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(N)+1):
        if prime[p]:
            prime[p*p::p] = bytes((N-p*p)//p + 1)
    return prime

def integral_bounds(a):
    k0 = D("1.00611486325")
    nstep = 1024
    den, num = D(0), D(0)
    for j in range(24*nstep+1):
        t = 1 + D(j)/nstep
        q = (-k0*t).exp()
        val = D(0)
        for k in range(32,0,-1):
            val = (val + a[k])*q
        w = D("0.5") if j in (0,24*nstep) else D(1)
        den += w*val*(1+1/t)
        num += w*val*(1-1/t)*t.ln()
    den, num = den/nstep, num/nstep
    err = D("0.0002")
    adjust = k0.ln() + D("0.57721566490")
    adjust -= sum(D(k).ln()/(k+1) for k in (3,4,13))
    lo = (num-err)/(den+err) + adjust - D("1e-9")
    hi = (num+err)/(den-err) + adjust + D("1e-9")
    return lo, hi

a, prime = class_traces(), sieve()
ell_lo, ell_hi = integral_bounds(a)
higher = 0
knots = []
for p in range(5,N+1):
    if not prime[p] or p==13:
        continue
    logp = int(D(p).ln()*Q)
    h = a[p]
    det = (1 if p%3==1 else -1)*(1 if pow(p,6,13)==1 else -1)
    higher += logp*((h*h-2*det)*p-h*det) // (p*(p*p-h*p+det))
    if h:
        knots.append((p,h,logp))

tail = 4*(D(N).ln()+1)/N + D("1e-9")
center_lo, center_hi = D("0.0629"), D("0.0642")
assert center_lo < ell_lo+D(higher)/Q-tail
assert ell_hi+D(higher)/Q+tail < center_hi
c_lo, c_hi = int(Q*center_lo), int(Q*center_hi)
sl, intercept, checked = 0, 0, 0
def check(y):
    pad = 10**8*(y+1)
    lower = y*(sl+c_lo)-intercept-pad
    upper = y*(sl+c_hi)-intercept+pad
    assert lower>0 and upper**2 < 9*y*SCALE**2

start = 10**4
for p,trace,logp in knots:
    if p>start and checked==0:
        check(start)
        checked += 1
    sl += trace*logp//p
    intercept += trace*logp
    if start<p<N:
        check(p)
        checked += 1
check(N)
print("vertices", checked+1, "range", start, N)
print("center lower and upper", ell_lo+D(higher)/Q-tail, ell_hi+D(higher)/Q+tail)

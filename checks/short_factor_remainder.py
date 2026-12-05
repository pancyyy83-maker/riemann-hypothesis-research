from fractions import Fraction
from math import isqrt

V = 64
def prime(p):
    return p >= 2 and all(p % d for d in range(2,isqrt(p)+1))
def leg(a,p):
    r = pow(a%p,(p-1)//2,p)
    return -1 if r == p-1 else r
def active(p):
    return p > 3 and p != 13 and p%3 == 1 and leg(p,13) == 1
def original(p):
    k = 2
    while True:
        w = pow(k,(p-1)//3,p)
        if w != 1:
            return (leg(1+4*w,p)+leg(1+4*w*w,p))//2
        k += 1
small = [p for p in range(2,2*V+1) if prime(p) and active(p)]
shell = [p for p in range(2*V+1,4*V+1) if prime(p) and active(p)]
def lift(sign):
    for q in range(4*V+1,2000001,4):
        if prime(q) and all(leg(q,p) == original(p) for p in small):
            if all(leg(q,p) == sign for p in shell):
                return q
    raise ValueError("search limit")
dp,dm = lift(1),lift(-1)
gap = sum(4*(Fraction(4*V,p)-1) for p in shell)
print("active primes <=",2*V,[(p,original(p)) for p in small])
print("shell",shell,"conductors",dp,dm,"gap",gap,float(gap))

from math import comb
H, K = 32768, 43
counts = [0]*(H+1)
bound = isqrt(2*H)
for x in range(-bound,bound+1):
    for y in range(-bound,bound+1):
        u,v = x*x+x*y+10*y*y,3*x*x+3*x*y+4*y*y
        if u <= H:
            counts[u] += 1
        if v <= H:
            counts[v] -= 1
assert all(c%2 == 0 for c in counts)
a = [c//2 for c in counts]
spf = list(range(H+1))
for p in range(2,isqrt(H)+1):
    if spf[p] == p:
        for n in range(p*p,H+1,p):
            if spf[n] == n:
                spf[n] = p

def coeffs(D):
    b, d = [0]*(H+1), [0]*(H+1)
    b[1] = d[1] = 1
    for n in range(2,H+1):
        p, r, power = spf[n],n,1
        while r%p == 0:
            r //= p
            power *= p
        if p in (2,3,13):
            local = a[power]
            tr = a[p]
            det = 1 if p == 2 else 0
        elif p == D:
            local = tr = det = 0
        else:
            tr = a[p] if D == 0 else (2*leg(D,p) if active(p) else 0)
            det = leg(-39,p)
            if power == p:
                local = tr
            else:
                local = tr*b[power//p]-det*b[power//(p*p)]
        b[n] = b[r]*local
        d[n] = d[r]*(-tr if power == p else det if power == p*p else 0)
    return b,d

def conv(f,g):
    h = [0]*(H+1)
    for i in range(1,H+1):
        if f[i]:
            for j in range(1,H//i+1):
                h[i*j] += f[i]*g[j]
    return h

results = []
for D in (0,dp,dm):
    b,d = coeffs(D)
    if D == 0:
        assert b == a
    short = d[:K+1]+[0]*(H-K)
    step = conv(short,b)
    term = short
    total = [0]*(H+1)
    for j in range(1,7):
        c = (-1)**(j-1)*comb(6,j)
        total = [t+c*v for t,v in zip(total,term)]
        if j < 6:
            term = conv(term,step)
    assert total == d
    results.append((b,d))
for b,d in results[1:]:
    assert b[1:2*V+1] == a[1:2*V+1]
    assert d[1:2*V+1] == results[0][1][1:2*V+1]
plus,minus = results[1][0],results[2][0]
assert all(plus[n]-minus[n] == 4*int(n in shell) for n in range(1,4*V+1))
actual_gap = sum((plus[n]-minus[n])*max(0,min(1,Fraction(4*V,n)-1))
                 for n in range(1,4*V+1))
assert actual_gap == gap
print("integer inverse-identity checks",3*H,"actual kernel gap",actual_gap)

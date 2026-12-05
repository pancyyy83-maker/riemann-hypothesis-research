from decimal import Decimal as Dm, getcontext
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

P = 160
D = 10**P
getcontext().prec = 250
den_step, last, cutoff = 48, 288, 352
b = F(3, 2)
T = F(103)
err = D//10**13

def floor_scaled(x):
    n, d = x.as_integer_ratio()
    return (D*n)//d

def ceil_scaled(x):
    return -floor_scaled(-x)

def box(x):
    x = F(x)
    return floor_scaled(x), ceil_scaled(x)

def add(x, y):
    return x[0]+y[0], x[1]+y[1]

def mul(x, y):
    p = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(p)//D, -(-max(p)//D)

def exp_box(x):
    def endpoint(n):
        return Dm(n).scaleb(-P).exp()
    return floor_scaled(endpoint(x[0]).next_minus()), ceil_scaled(endpoint(x[1]).next_plus())

def atan_inv(q):
    v = sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(128))
    return v, v+F(1,257*q**257)

a5, a239 = atan_inv(5), atan_inv(239)
pi = (16*a5[0]-4*a239[1], 16*a5[1]-4*a239[0])
rt = isqrt(39*D*D)
lam = (floor_scaled(2*pi[0]*D/(rt+1)), ceil_scaled(2*pi[1]*D/rt))

def theta_coefficients(n):
    counts = [0]*(n+1)
    R = isqrt(2*n)+1
    for x in range(-R,R+1):
        for y in range(-R,R+1):
            for sign, value in ((1,x*x+x*y+10*y*y),(-1,3*x*x+3*x*y+4*y*y)):
                if value <= n:
                    counts[value] += sign
    assert all(c%2 == 0 for c in counts)
    return [c//2 for c in counts]

def get_weights():
    coeff = theta_coefficients(cutoff)
    weights = []
    for j in range(last+1):
        v = F(j,den_step)
        arg = mul(lam, exp_box(box(v)))
        q = exp_box((-arg[1],-arg[0]))
        val = (0,0)
        for c in reversed(coeff):
            val = add(mul(val,q),(D*c,D*c))
        val = mul(val, exp_box(box(v/2)))
        w = val[0]//den_step, -(-val[1]//den_step)
        assert w[1]-w[0] < D//10**145
        weights.append((w[0]+w[1])//2)
    return weights

weights = get_weights()

@lru_cache(None)
def cis(angle):
    x = floor_scaled(abs(angle))
    assert x <= 3*D
    re, im, term = D, 0, D
    for k in range(1,181):
        term = (term*x)//(D*k)
        if term == 0:
            break
        if k%4 == 0: re += term
        if k%4 == 1: im += term
        if k%4 == 2: re -= term
        if k%4 == 3: im -= term
    return re, im if angle >= 0 else -im

@lru_cache(None)
def exponential(x):
    return exp_box(box(x))[0]

def polynomial(z):
    zr, zi = z
    re, im = 0, 0
    for w in reversed(weights):
        re, im = w+(re*zr-im*zi)//D, (re*zi+im*zr)//D
    return re, im

def value(sigma, t):
    a = sigma-F(1,2)
    c, sn = cis(t/den_step)
    if a == 0:
        real = 2*polynomial((c,sn))[0]-weights[0]
    else:
        ep, em = exponential(a/den_step), exponential(-a/den_step)
        rp, ip = polynomial((ep*c//D,ep*sn//D))
        rm, im = polynomial((em*c//D,-em*sn//D))
        cr, si = cis(b*a)
        real = ((rp+rm-weights[0])*cr + (ip+im)*si)//D
    return real*exponential(b*t)//D

def phase_ok(t, m):
    # log((4+t^2)*39/(4*pi^2)), with outward bounds
    xs = [F((4+t*t)*39,4)/p**2 for p in reversed(pi)]
    ints = (box(xs[0])[0], box(xs[1])[1])
    logs = (floor_scaled(Dm(ints[0]).scaleb(-P).ln().next_minus()),
            ceil_scaled(Dm(ints[1]).scaleb(-P).ln().next_plus()))
    vs = [t*F(n,2*D)-t+3*p/4-F(9,4) for n,p in zip(logs,pi)]
    closeness = max(abs(vs[0]-m*pi[1]), abs(vs[1]-m*pi[0]))
    return closeness+3/t+1+F(1,16) < pi[0]/2

def top_bound(t,m,sub=128):
    sgn = (-1)**m
    vals = [sgn*value(F(1,2)+F(j,3*sub), t)
            for j in range(9*sub//2+1)]
    lower = min(vals)
    for j in range(0,len(vals)-1,3):
        a,c,e,f = vals[j:j+4]
        lower = min(lower,(54*c-27*e-15*a+6*f)//18,
                          (54*e-27*c+6*a-15*f)//18)
    return F(lower-6*err,D)-F(25000000,24*81*sub**4)

def critical_sign(t):
    val = value(F(1,2),t)
    assert abs(val) > err, ("endpoint",t)
    return 1 if val > 0 else -1

def critical_brackets(t):
    scale = 16
    assert (t*scale).denominator == 1
    intervals = []
    prev = critical_sign(F(0))
    for j in range(1,int(t*scale)+1):
        now = critical_sign(F(j,scale))
        if now != prev:
            u,v = F(j-1,scale),F(j,scale)
            for _ in range(14):
                mid = (u+v)/2
                if critical_sign(mid) == prev:
                    u = mid
                else:
                    v = mid
            intervals.append((u,v))
        prev = now
    return intervals

if __name__ == "__main__":
    m = 119
    assert phase_ok(T,m)
    lower = top_bound(T,m)
    print("horizontal lower bound in millionths:", (10**6*lower)//1, flush=True)
    assert lower > 0
    roots = critical_brackets(T)
    assert len(roots) == m
    assert all(v-u == F(1,2**18) for u,v in roots)
    print("positive zeros",len(roots),"denominator",2**18)
    print("left numerators", [int(u*2**18) for u,v in roots])

from math import gcd, isqrt

H = 65536
q1 = [0]*(H+1)
q2 = [0]*(H+1)
# Q1 >= (x*x+y*y)/2 and Q2 >= (x*x+y*y)/2.
bound = isqrt(2*H)
for x in range(-bound, bound+1):
    for y in range(-bound, bound+1):
        n1 = x*x+x*y+10*y*y
        n2 = 3*x*x+3*x*y+4*y*y
        if n1 <= H:
            q1[n1] += 1
        if n2 <= H:
            q2[n2] += 1
assert all((u-v)%2 == 0 for u,v in zip(q1,q2))
a = [(u-v)//2 for u,v in zip(q1,q2)]
assert a[1] == 1
spf = list(range(H+1))
for p in range(2,isqrt(H)+1):
    if spf[p] == p:
        for n in range(p*p,H+1,p):
            if spf[n] == n:
                spf[n] = p

def factor(n):
    result = {}
    while n > 1:
        p = spf[n]
        e = 0
        while n%p == 0:
            n //= p
            e += 1
        result[p] = e
    return result

def symbol(x,p):
    r = pow(x%p,(p-1)//2,p)
    return -1 if r == p-1 else r

def prime_trace(p):
    if p%3 != 1:
        return 0
    # The two nontrivial cube roots give the two quadratic discriminants.
    b = 2
    while True:
        w = pow(b,(p-1)//3,p)
        if w != 1:
            break
        b += 1
    return symbol(1+4*w,p) + symbol(1+4*w*w,p)

factors = [factor(n) for n in range(H+1)]
primes = [p for p in range(5,H+1) if spf[p] == p and p != 13]
trace = {p:prime_trace(p) for p in primes}
assert all(a[p] == t for p,t in trace.items())
active = [p for p in primes if trace[p]]
pairs = pos = neg = 0
for i,p in enumerate(active):
    if p*p >= H:
        break
    for j in range(i+1,len(active)):
        q = active[j]
        n = p*q
        if n > H:
            break
        sigprod = trace[p]*trace[q]//4
        assert q1[n]-q2[n] == 8*sigprod
        pairs += 1
        pos += sigprod > 0
        neg += sigprod < 0

inv = [0]*(H+1)
inv[1] = 1
for m in range(1,H+1):
    if inv[m]:
        for n in range(2,H//m+1):
            inv[m*n] -= inv[m]*a[n]

# Keep the coefficient of each formal log(p) as an integer.
rhs = [{} for _ in range(H+1)]
for m in range(2,H+1):
    if not inv[m] or gcd(m,78) != 1:
        continue
    for n in range(1,H//m+1):
        if not a[n] or gcd(n,78) != 1:
            continue
        out = rhs[m*n]
        for p,e in factors[m].items():
            out[p] = out.get(p,0) - inv[m]*a[n]*e

checks = 0
for n in range(1,H+1):
    if gcd(n,78) != 1:
        continue
    nonzero = {p:v for p,v in rhs[n].items() if v}
    expected = {}
    if len(factors[n]) == 1:
        p,k = next(iter(factors[n].items()))
        det = symbol(-39,p)
        before, now = 2,trace[p]
        for _ in range(1,k):
            before, now = now, trace[p]*now-det*before
        if now:
            expected[p] = now
    assert nonzero == expected
    checks += 1
print("good primes",len(primes),"active",len(active))
print("semiprimes",pairs,"positive",pos,"negative",neg)
print("checked log coefficients at good integers",checks)
for n in (43,61,103,43*61,43*103):
    print(n, q1[n], q2[n], a[n])

from fractions import Fraction as F

Y, B, limit = 2**12, 2**10, 6*2**12
D, root_scale, out_scale = 2**64, 2**32, 2**56
assert Y**5 == B**6 and limit <= H

def log_small(t):
    assert F(1) <= t <= 2
    z = (t-1)/(t+1)
    power, acc = z, F(0)
    for j in range(26):
        acc += 2*power/(2*j+1)
        power *= z*z
    tail = 2*power/(53*(1-z*z))
    return (D*acc)//1, -((-D*(acc+tail))//1)

l2, u2 = log_small(F(2))
logs = {}
for p in range(2,limit+1):
    if spf[p] == p:
        k = p.bit_length()-1
        lo, hi = log_small(F(p,1<<k))
        logs[p] = k*l2+lo, k*u2+hi

zlo = Y*(3*l2 + log_small(F(12*l2,8*D))[0])
zhi = Y*(3*u2 + log_small(F(12*u2,8*D))[1])
last = -(-2*zhi//D)
assert last <= limit
coeff = [0]*(limit+1)
err = 0
for m in range(B+1,limit+1):
    if inv[m] == 0:
        continue
    lo = sum(e*logs[p][0] for p,e in factors[m].items())
    hi = sum(e*logs[p][1] for p,e in factors[m].items())
    for n in range(1,limit//m+1):
        mul = inv[m]*a[n]
        coeff[m*n] += mul*lo
        err += abs(mul)*(hi-lo)
pref, divpref = [0],[0]
for n in range(1,limit+1):
    pref.append(pref[-1]+coeff[n])
    divpref.append(divpref[-1]+coeff[n]//n)
err += limit**2

def endpoint(i):
    j = i//2
    return 2*pref[j]-pref[i]+i*(divpref[i]-divpref[j])

area_lo = area_hi = 0
for i in range(2*Y,last):
    left, right = endpoint(i), endpoint(i+1)
    lenlo = min(D,max(0,2*zlo-D*i))
    lenhi = min(D,max(0,2*zhi-D*i))
    if lenlo == D:
        triple = left*left+left*right+right*right
        loss = 3*err*(2*max(abs(left),abs(right))+err)
        qlo, qhi = max(0,triple-loss),triple+loss
    else:
        l, h = min(left,right)-err,max(left,right)+err
        qlo = 3*max(0,l,-h)**2
        qhi = 3*max(abs(l),abs(h))**2
    root_lo = isqrt(2*(i+1)*root_scale**2)
    root_hi = isqrt(2*i*root_scale**2)+1
    numlo = 2*out_scale*lenlo*qlo*root_lo
    numhi = 2*out_scale*lenhi*qhi*root_hi
    area_lo += numlo//(3*D**3*root_scale*(i+1)**3)
    area_hi += -(-numhi//(3*D**3*root_scale*i**3))
print("whole residual square integral times",out_scale,area_lo,area_hi)

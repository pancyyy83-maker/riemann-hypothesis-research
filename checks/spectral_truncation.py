from fractions import Fraction as F
from math import isqrt

Y, step = 2**23, 64
limit = 6*Y
D, bins, terms = 2**64, 2048, 20
scale, root_scale = 2**56, 2**32

def log_bounds(t):
    assert 1 <= t <= 2
    z = (t-1)/(t+1)
    term, total = z, F(0)
    for j in range(terms):
        total += 2*term/(2*j+1)
        term *= z*z
    rest = 2*term/((2*terms+1)*(1-z*z))
    return (D*total)//1, -((-D*(total+rest))//1)

lo2, hi2 = log_bounds(F(2))
table = [log_bounds(F(bins+i,bins)) for i in range(bins)]
loss = -(-D//(3*bins**3))
max_gap = ((limit.bit_length()-1)*(hi2-lo2)
           + max(h-l for l,h in table) + 1 + loss)

def prime_log_lower(p):
    m = p.bit_length()-1
    base = 1 << m
    k = (p-base)*bins//base
    vnum, vden = p*bins-base*(bins+k), base*(bins+k)
    quadratic = (D*vnum*(2*vden-vnum))//(2*vden*vden)
    return m*lo2+table[k][0]+quadratic

sieve = bytearray(b'\1')*(limit//2+1)
sieve[0] = 0
for p in range(3,isqrt(limit)+1,2):
    if sieve[p//2]:
        start = p*p//2
        sieve[start::p] = bytes((len(sieve)-1-start)//p+1)

# Bits 1 and 2 record the representations by Q1 and Q2, respectively.
represented = bytearray(limit//2+1)
for coef, other, bit in ((1,39,1),(3,13,2)):
    for v in range(1, isqrt(4*limit//other)+1):
        rest = other*v*v
        bound = isqrt((4*limit-rest)//coef)
        for m in range(1 if v%2 else 2,bound+1,2):
            n = (coef*m*m+rest)//4
            if n%2:
                represented[n//2] |= bit

def via_field(p):
    if p%3 == 2:
        return 0
    k,w = 1,1
    while w == 1:
        k += 1
        w = pow(k,(p-1)//3,p)
    def legendre(a):
        return 1 if pow(a,(p-1)//2,p) == 1 else -1
    return 2+legendre(1+4*w)+legendre(1+4*w*w)

aux = (5,7,11,17)
square_res = [{i*i%q for i in range(1,q)} for q in aux]
cell, signed = [0]*16, [0]*16
sq13 = {1,3,4,9,10,12}
blocks = limit//step
weights, quotients = [0]*(blocks+1), [0]*(blocks+1)
mass = checks = good = 0
for p in range(5,limit,2):
    if not sieve[p//2] or p == 13:
        continue
    good += 1
    active = p%3 == 1 and p%13 in sq13
    mask = represented[p//2]
    if active:
        assert mask in (1,2)
        sign = 1 if mask == 1 else -1
        r = 2+2*sign
        if Y < p <= 2*Y:
            key = sum(1<<j for j,q in enumerate(aux) if p%q not in square_res[j])
            cell[key] += 1
            signed[key] += sign
    else:
        assert mask == 0
        r = 1+(1 if p%3 == 1 else -1)
    if p <= 1000 or good%257 == 0:
        assert via_field(p) == r
        checks += 1
    if r:
        block = (p+step-1)//step
        l = prime_log_lower(p)
        weights[block] += r*l
        quotients[block] += r*(l//p)
        mass += r
for i in range(1,blocks+1):
    weights[i] += weights[i-1]
    quotients[i] += quotients[i-1]

def p_lower(i):
    a = i*step
    return (2*weights[i]-weights[2*i]
            +2*a*(quotients[2*i]-quotients[i]))

# Z/Y = log(23 log 2) = 3 log 2 + log((23 log 2)/8).
zlo = Y*(3*lo2+log_bounds(F(23*lo2,8*D))[0])
zhi = Y*(3*hi2+log_bounds(F(23*hi2,8*D))[1])
last_full = zlo//(D*step)
last_cover = -(-zhi//(D*step))
assert last_cover <= 3*Y//step
p_error = mass*(max_gap+limit)
lower_area = upper_area = 0
for i in range(Y//step,last_cover):
    a, b = i*step,(i+1)*step
    approx = p_lower(i)
    rounding = mass*(1+(max_gap+a-1)//a)
    slope_lo = 2*(lo2-(quotients[2*i+2]-quotients[i])-rounding)
    slope_hi = 2*(hi2-(quotients[2*i]-quotients[i+1]))
    hi_u = max(0,2*a*hi2-approx+step*max(0,slope_hi))
    lo_u = max(0,2*a*lo2-approx-p_error+step*min(0,slope_lo))
    lo_len = min(D*step,max(0,zlo-D*a))
    hi_len = min(D*step,max(0,zhi-D*a))
    ra = isqrt(isqrt(a*root_scale**4))+1
    rb = isqrt(isqrt(b*root_scale**4))
    upper_area += -(-(scale*hi_len*hi_u*ra)//(D*D*root_scale*a*a))
    lower_area += (scale*lo_len*lo_u*rb)//(D*D*root_scale*b*b)
print("good primes, root mass, independent checks",good,mass,checks)
print("bounds for I times",scale,lower_area,upper_area)
print("endpoint grid",last_full*step,last_cover*step)
print("cell sizes",cell)
print("unweighted signed cells",signed)
print("largest off-diagonal Gram entry",
      max(abs(sum((-1)**((j&g).bit_count())*n for g,n in enumerate(cell)))
          for j in range(1,16)))

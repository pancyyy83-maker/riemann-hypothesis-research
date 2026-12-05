from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt

LOW, HIGH, STEP = 2**12, 2**22, 8
D, BINS, TERMS = 2**48, 4096, 15

def scaled_log_bounds(t):
    z = (t - 1) / (t + 1)
    power = z
    total = F(0)
    for j in range(TERMS):
        total += 2 * power / (2*j + 1)
        power *= z*z
    tail = 2 * power / ((2*TERMS + 1) * (1-z*z))
    return (int(D * total), -(-(D * (total+tail)) // 1))

lo2, hi2 = scaled_log_bounds(F(2))
table = [scaled_log_bounds(F(BINS+i, BINS))[0] for i in range(BINS)]

def lower_log(p):
    m = p.bit_length() - 1
    k = ((p - (1 << m)) * BINS) >> m
    return m * lo2 + table[k]

def roots(p):
    if p % 3 == 2:
        return 0
    if p % 13 not in {1, 3, 4, 9, 10, 12}:
        return 2
    b, w = 1, 1
    while w == 1:
        b += 1
        w = pow(b, (p-1)//3, p)
    return 4 if pow(1 + 4*w, (p-1)//2, p) == 1 else 0

n = 2*HIGH
sieve = bytearray(b'\x01') * (n+1)
sieve[:2] = b'\0\0'
for p in range(2, isqrt(n)+1):
    if sieve[p]:
        sieve[p*p::p] = bytes((n-p*p)//p + 1)

primes, weights, divided = [], [0], [0]
checked = 0
hist = {0: 0, 2: 0, 4: 0}
for p in range(5, n+1, 2):
    if not sieve[p] or p == 13:
        continue
    r = roots(p)
    hist[r] += 1
    if p <= 2000:
        direct = sum((j**4-2*j**3+2*j*j-j+1) % p == 0 for j in range(p))
        assert direct == r
        checked += 1
    if r:
        l = lower_log(p)
        primes.append(p)
        weights.append(weights[-1]+r*l)
        divided.append(divided[-1]+r*(l//p))

def certified_hundredths(power, ratio):
    """Least c >= 0 with (c/100)**power >= numerator/denominator."""
    numerator, divisor = ratio
    left, right = 0, 1
    while right**power * divisor < 100**power * numerator:
        right *= 2
    while left < right:
        mid = (left + right)//2
        if mid**power * divisor >= 100**power * numerator:
            right = mid
        else:
            left = mid + 1
    return left

records = {2: (0, 1), 4: (0, 1)}
where = {}
for a in range(LOW, HIGH, STEP):
    end = min(HIGH, a+STEP)
    i, j = bisect_right(primes, a), bisect_right(primes, 2*a)
    p_lower = 2*weights[i]-weights[j]+2*a*(divided[j]-divided[i])
    deficit = max(0, 2*end*hi2 - p_lower)
    for power in (2, 4):
        num, den = deficit**power, D**power*a**(power-1)
        u, v = records[power]
        if num*v > u*den:
            records[power], where[power] = (num, den), a
print("root histogram", hist, "direct checks", checked)
print("cells", (HIGH-LOW)//STEP, "log2 bounds", lo2, hi2)
for power in (2, 4):
    print(power, certified_hundredths(power, records[power]), where[power])

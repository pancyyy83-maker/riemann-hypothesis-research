from math import gcd, isqrt

limit = 100_000
r1 = [0] * (limit + 1)
r2 = [0] * (limit + 1)
bound = 2 * isqrt(limit) + 2
for u in range(-bound, bound + 1):
    for v in range(-bound, bound + 1):
        n1 = u*u + u*v + 10*v*v
        n2 = 3*u*u + 3*u*v + 4*v*v
        if n1 <= limit:
            r1[n1] += 1
        if n2 <= limit:
            r2[n2] += 1

a = [0] * (limit + 1)
for n in range(1, limit + 1):
    if gcd(n, 78) == 1:
        assert (r1[n] - r2[n]) % 2 == 0
        a[n] = (r1[n] - r2[n]) // 2
d = [0] * (limit + 1)
d[1] = 1
for m in range(1, limit + 1):
    if d[m]:
        for k in range(2, limit // m + 1):
            d[m*k] -= d[m] * a[k]

least = list(range(limit + 1))
for p in range(2, isqrt(limit) + 1):
    if least[p] == p:
        for n in range(p*p, limit + 1, p):
            if least[n] == n:
                least[n] = p

def inverse_local(n):
    if gcd(n, 78) > 1:
        return 0
    value = 1
    while n > 1:
        p = least[n]
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent > 2:
            return 0
        if exponent == 1:
            value *= -a[p]
        else:
            chi3 = 1 if p % 3 == 1 else -1
            chi13 = 1 if pow(p, 6, 13) == 1 else -1
            value *= chi3 * chi13
    return value

assert all(d[n] == inverse_local(n) for n in range(1, limit + 1))
assert (a[43], a[61], a[1039], a[1453]) == (2, -2, 2, 2)
assert 1453**2 > 2 * 1000**2

for Y in (200, 500, 1000):
    primes = [p for p in range(Y, 2*Y)
              if least[p] == p and 2*Y**8 < p**8 <= 8*Y**8]
    for h in (1, 43, 61):
        x = h * Y**2
        for q in primes:
            r = h*q
            divisors = (1, q) if h == 1 else (1, h, q, r)
            coeff = sum(d[j]*a[r//j] for j in divisors if j*j > x)
            expected = -a[q] if h == 1 else a[h]*a[q]
            assert coeff == expected
    print(Y, len(primes), sum(a[p] != 0 for p in primes),
          sum(p*a[p] for p in primes))
# 200 8 0 0
# 500 18 4 -36
# 1000 29 8 4648

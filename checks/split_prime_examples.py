from math import isqrt

limit = 1000
aux = (43, 59, 67)
bad = {2, 3, 13, *aux}
group_order = 8 * 2**len(aux)
r1 = [0] * (limit + 1)
r2 = [0] * (limit + 1)
# Completing the square in each form gives |u|, |v| < 40 here.
for u in range(-40, 41):
    for v in range(-40, 41):
        n1 = u*u + u*v + 10*v*v
        n2 = 3*u*u + 3*u*v + 4*v*v
        if n1 <= limit:
            r1[n1] += 1
        if n2 <= limit:
            r2[n2] += 1

def multiply_mod_g(a, b, p):
    coeff = [0] * 7
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            coeff[i+j] += ai * bj
    for i in (6, 5, 4):
        # T^4 = -1 + T - 2 T^2 + 2 T^3
        for j, c in enumerate((-1, 1, -2, 2)):
            coeff[i-4+j] += c * coeff[i]
    return tuple(c % p for c in coeff[:4])

def power_mod_g(a, n, p):
    result = (1, 0, 0, 0)
    while n:
        if n % 2:
            result = multiply_mod_g(result, a, p)
        a = multiply_mod_g(a, a, p)
        n //= 2
    return result

T = (0, 1, 0, 0)
split_base, split_aux = [], []
prime_checks = power_checks = 0
for p in range(2, limit+1):
    if p in bad or any(p % d == 0 for d in range(2, isqrt(p)+1)):
        continue
    alpha = 1 if p % 3 == 1 else -1
    beta = 1 if pow(p, 6, 13) == 1 else -1
    split_M = all(pow(p, (q-1)//2, q) == 1 for q in aux)
    frobenius_power = T
    for j in range(1, 9):
        frobenius_power = power_mod_g(frobenius_power, p, p)
        identity = (frobenius_power == T)
        if j == 1:
            splits = identity
            if splits:
                split_base.append(p)
            if splits and split_M:
                split_aux.append(p)
            trace = 4 * splits - 2 * (alpha == beta == 1)
            assert 2 * trace == r1[p] - r2[p]
            prime_checks += 1
        regular = group_order * (identity and (j % 2 == 0 or split_M))
        if j % 2 == 0:
            m = j // 2
            regular -= (group_order // 4) * (3 + alpha**m + beta**m - (alpha*beta)**m)
        expected = group_order * (j % 2 == 1 and splits and split_M)
        assert regular == expected
        power_checks += 1

print(prime_checks, power_checks, len(split_base), split_aux)
# 162 1296 15 [181, 439]

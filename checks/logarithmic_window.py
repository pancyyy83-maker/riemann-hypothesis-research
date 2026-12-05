from fractions import Fraction
from itertools import compress
from math import isqrt

first, last = 16, 26
limit = 15 * (1 << last) // 4
size = (limit + 1) // 2
prime = bytearray([1]) * size
prime[0] = 0
for p in range(3, isqrt(limit) + 1, 2):
    if prime[p // 2]:
        start = p*p // 2
        prime[start::p] = bytes((size - 1 - start) // p + 1)

squares = {k*k % 13 for k in range(1, 13)}
def trace(p):
    base = 2
    root = pow(base, (p - 1) // 3, p)
    while root == 1:
        base += 1
        root = pow(base, (p - 1) // 3, p)
    assert (root*root + root + 1) % p == 0
    leg = pow(4 + root, (p - 1) // 2, p)
    assert leg in (1, p - 1)
    return 2 if leg == 1 else -2

assert (trace(43), trace(199)) == (2, -2)
bounds = []
for j in range(first, last + 1):
    R = 1 << j
    upper = 15*R // 4
    total = low = high = count = 0
    mask = memoryview(prime)[R // 2:upper // 2]
    for p in compress(range(R + 1, upper + 1, 2), mask):
        if p % 3 == 1 and p % 13 in squares:
            total += trace(p)
            low, high = min(low, total), max(high, total)
            count += 1
    D = high - low
    bound = Fraction(3*(2*j + 5)*D**2, 32*isqrt(R**3))
    bounds.append(bound)
    print(j, count, D, bound, flush=True)
assert max(bounds) == Fraction(58719, 33554432)
print("MAX", max(bounds))

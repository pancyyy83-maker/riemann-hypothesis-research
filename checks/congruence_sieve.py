from collections import deque
from fractions import Fraction
from itertools import compress
from math import isqrt

first, last = 16, 25
limit = 13 * (1 << last) // 4
size = (limit + 1) // 2
prime = bytearray([1]) * size              # index n//2 denotes odd n
prime[0] = 0
for p in range(3, isqrt(limit) + 1, 2):
    if prime[p // 2]:
        start = p * p // 2
        prime[start::p] = bytes((size - 1 - start) // p + 1)

forms = bytearray(size)

def mark_form(A, B, bit):
    for v in range(isqrt(4 * limit // B) + 1):
        tail = B * v * v
        hi = isqrt((4 * limit - tail) // A)
        for w in range(v % 2, hi + 1, 2):
            n = (A * w * w + tail) // 4
            if n % 2 and prime[n // 2]:
                forms[n // 2] |= bit

def sign_from_field(p):
    # At an active p, either nontrivial cube root gives the same sign.
    base = 2
    root = pow(base, (p - 1) // 3, p)
    while root == 1:
        base += 1
        root = pow(base, (p - 1) // 3, p)
    assert (root * root + root + 1) % p == 0
    symbol = pow(4 + root, (p - 1) // 2, p)
    assert symbol in (1, p - 1)
    return 2 if symbol == 1 else -2

def upper_millionths(x):
    return (1_000_000 * x.numerator + x.denominator - 1) // x.denominator

mark_form(1, 39, 1)
mark_form(3, 13, 2)
squares13 = {k * k % 13 for k in range(1, 13)}
raw_bounds, far_bounds = [], []
for j in range(first, last + 1):
    R = 1 << j
    upper = 13 * R // 4
    assert 43 * (2 * R)**2 * 4**200 < 5**200
    total = lowest = highest = N = P = 0
    queue = deque()
    mask = memoryview(prime)[R // 2:upper // 2]
    for p in compress(range(R + 1, upper + 1, 2), mask):
        flag = forms[p // 2]
        active = p % 3 == 1 and p % 13 in squares13
        assert (flag in (1, 2)) == active and flag != 3
        if not active:
            continue
        trace = 2 if flag == 1 else -2
        assert sign_from_field(p) == trace
        while queue and (p - queue[0])**2 > queue[0]:
            queue.popleft()
        P += len(queue)
        queue.append(p)
        N += 1
        total += trace
        lowest, highest = min(lowest, total), max(highest, total)
    D = highest - lowest
    denom = isqrt(R**3)
    raw = Fraction((2*j + 5) * D**2, 16 * denom)
    far = raw + Fraction((j + 2) * (N + 2*P), 4 * denom)
    raw_bounds.append(raw)
    far_bounds.append(far)
    print(j, N, P, D, upper_millionths(raw), upper_millionths(far), flush=True)
assert max(raw_bounds) == Fraction(16317, 16777216)
assert max(far_bounds) == Fraction(470547, 33554432)
print("MAX", max(raw_bounds), max(far_bounds))

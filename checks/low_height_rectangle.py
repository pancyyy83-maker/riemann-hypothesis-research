from fractions import Fraction as F
from math import factorial, isqrt

D, GRID = 10**12, 256
def down(x):
    return F((D*x)//1, D)
def up(x):
    return -down(-x)

def exp_minus(x):
    # On this range the alternating terms of exp(-x/16) decrease.
    z = -x/16
    high = sum(z**k/factorial(k) for k in range(11))
    low = high + z**11/factorial(11)
    return down(down(low)**16), up(up(high)**16)

def cos_floor(right):
    if right >= 3:
        return F(-1)
    z = (right-1)/(right+1)
    h = 2*sum(z**(2*k+1)/(2*k+1) for k in range(16))
    h += 2*z**33/(33*(1-z*z))
    v = up(3*h)
    if v > 3:
        return F(-1)
    poly = sum((-1)**k*v**(2*k)/factorial(2*k) for k in range(6))
    return max(F(-1), down(poly))

total = 0
tail_q = F(61,10000)
for i in range(GRID, 8*GRID):
    a, b = F(i, GRID), F(i+1, GRID)
    qlo = exp_minus(F(1007,1000)*b)[0]
    qhi = exp_minus(F(1006,1000)*a)[1]
    flo = qlo*(1-qhi**2-qhi**3-tail_q)
    fhi = qhi*(1-qlo**2-qlo**3+tail_q)
    assert flo > 0
    c = cos_floor(b)
    weight = F(isqrt((4*D**2/b)//1), D) if c >= 0 else (1+1/a)
    lower = c*weight*(flo if c >= 0 else fhi)
    total += (D*lower)//1
answer = F(total, D*GRID)-F(1,2000)
print("grid sum numerator", total, "denominator", D*GRID)
print("lower bound after tail", answer, "larger than 9/1000:", answer>F(9,1000))

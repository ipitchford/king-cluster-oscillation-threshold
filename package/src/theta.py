"""Sine estimate of the paper: |sin v - sin w|^2 <= 1.46 |v-w|. Exact rational arithmetic."""
from fractions import Fraction as F
def need(ok, why):
    if not ok:
        raise ValueError(why)
# 2(1-cos u)/u <= p(u) for 0 < u <= 11/4, by the alternating series
c = {1: F(1), 3: F(-1, 12), 5: F(1, 360), 7: F(-1, 20160), 9: F(1, 1814400)}
fact = 1
for n in range(1, 11):
    fact *= n
    if n % 2 == 0:
        need(c[n - 1] == F(2 * (-1) ** (n // 2 + 1), fact), "coefficient")
p = lambda u: sum(a * u ** n for n, a in c.items())
d = lambda u: sum(n * a * u ** (n - 1) for n, a in c.items())
b = F(11, 4)
need((b * b) / 12 < 1, "alternation")
need(-F(1, 2) + b ** 2 / 18 + b ** 6 / 25200 < 0, "concavity")
u = F(7, 3)
need(d(u) < 0, "slope")
top = p(u) - u * d(u)
need(top == F(1851737293, 1275458400) and top < F(1452, 1000), "tangent")
need(4 / b < F(146, 100) and F(1452, 1000) < F(1.46), "constant")
print("sine estimate proved with the constant 1.46")

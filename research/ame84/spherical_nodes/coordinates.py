"""Reconstruct the same four levels in spherical coordinates and verify their invariants."""
from fractions import Fraction
from itertools import product
from math import acos, atan2, comb, cos, hypot, prod, sin, sqrt

vertices = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
reconstructed = []
for vertex in vertices:
    x, y, z = (a / sqrt(3) for a in vertex)
    theta, phi = acos(z), atan2(y, x)
    direction = (sin(theta) * cos(phi), sin(theta) * sin(phi), cos(theta))
    assert hypot(*(a - b for a, b in zip(direction, (x, y, z)))) < 1e-15
    reconstructed.append(direction)

def dot(u, v):
    return sum(x * y for x, y in zip(u, v))

def determinant(u, v, w):
    return sum(u[i] * (v[(i+1)%3] * w[(i+2)%3] - v[(i+2)%3] * w[(i+1)%3])
               for i in range(3))

for i, j in product(range(4), repeat=2):
    exact_inner = Fraction(dot(vertices[i], vertices[j]), 3)
    assert exact_inner == (1 if i == j else Fraction(-1, 3))
    assert abs(dot(reconstructed[i], reconstructed[j]) - exact_inner) < 1e-15
for i, j, k in product(range(4), repeat=3):
    volume = determinant(vertices[i], vertices[j], vertices[k])
    sampled = determinant(reconstructed[i], reconstructed[j], reconstructed[k])
    assert abs(volume - (3 * sqrt(3)) * sampled) < 1e-14

# f agrees with the indicator of eight clicks on the even outcomes.
def f(k):
    return Fraction(prod(k - m for m in (0, 2, 4, 6)), 384)

assert all(f(k) == int(k == 8) for k in (0, 2, 4, 6, 8))
coefficients = [sum((-1)**(j-i) * comb(j, i) * f(i) for i in range(j+1))
                for j in range(5)]
probability = sum(c * Fraction(comb(8, j), 4**j) for j, c in enumerate(coefficients))
assert probability == Fraction(-13, 2048)
print(f"16 inner products and 64 oriented volumes agree. AME plus swap symmetry gives P(K=8) = {probability}.")

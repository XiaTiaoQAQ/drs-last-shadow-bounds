"""Exact arithmetic in Q(sqrt(2))[t]. Coefficients of polynomials are ascending."""

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, isqrt


@dataclass(frozen=True, slots=True)
class K:
    a: int = 0
    b: int = 0
    d: int = 1

    def __post_init__(self):
        if any(type(x) is not int for x in (self.a, self.b, self.d)) or not self.d:
            raise ValueError("invalid field element")
        g = gcd(self.a, gcd(self.b, self.d)) * (1 if self.d > 0 else -1)
        if g != 1:
            for name in ("a", "b", "d"):
                object.__setattr__(self, name, getattr(self, name) // g)

    @staticmethod
    def read(value):
        if isinstance(value, K):
            return value
        if isinstance(value, (list, tuple)):
            return K(*value)
        q = Fraction(value)
        return K(q.numerator, 0, q.denominator)

    def __add__(self, other):
        if not isinstance(other, (K, int)):
            return NotImplemented
        z = K.read(other)
        return K(self.a * z.d + self.d * z.a, self.b * z.d + self.d * z.b, self.d * z.d)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b, self.d)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, (K, int)):
            return NotImplemented
        z = K.read(other)
        return K(
            self.a * z.a + 2 * self.b * z.b, self.a * z.b + self.b * z.a, self.d * z.d
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = K.read(other)
        return self * K(z.a * z.d, -z.b * z.d, z.a * z.a - 2 * z.b * z.b)

    def __rtruediv__(self, other):
        return K.read(other) / self

    def __pow__(self, n):
        if n < 0:
            return (1 / self) ** (-n)
        v = ONE
        z = self
        while n:
            if n % 2:
                v = v * z
            n //= 2
            if n:
                z = z * z
        return v

    def sign(self):
        a, b = self.a, self.b
        if not a or not b or (a > 0) == (b > 0):
            return int(a > 0 or b > 0) - int(a < 0 or b < 0)
        disc = a * a - 2 * b * b
        return (1 if a > 0 else -1) * (1 if disc > 0 else -1)

    def floor_scaled(self, scale):
        b = scale * self.b
        n = isqrt(2 * b * b)
        return (self.a * scale + (n if b >= 0 else -n - 1)) // self.d

    def serialize(self):
        return [self.a, self.b, self.d]


ZERO = K()
ONE = K(1)
RHO = K(1, 1)
ROOT = K(0, 1)


class Poly(tuple):
    def __new__(cls, coeffs=()):
        if isinstance(coeffs, (int, K)):
            coeffs = (K.read(coeffs),)
        seq = list(coeffs)
        while seq and seq[-1] == ZERO:
            seq.pop()
        return super().__new__(cls, seq)

    def at(self, t):
        value = ZERO
        for a in reversed(self):
            value = value * t + a
        return value

    def __add__(self, other):
        z = Poly(other)
        return Poly(
            [
                (self[i] if i < len(self) else ZERO) + (z[i] if i < len(z) else ZERO)
                for i in range(max(len(self), len(z)))
            ]
        )

    __radd__ = __add__

    def __neg__(self):
        return Poly([-c for c in self])

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        z = Poly(other)
        v = [ZERO] * (len(self) + len(z))
        for i, a in enumerate(self):
            for j, b in enumerate(z):
                v[i + j] += a * b
        return Poly(v)

    __rmul__ = __mul__


T = Poly([ZERO, ONE])


def dot(u, v):
    return sum((a * b for a, b in zip(u, v, strict=True)), ZERO)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def positive_definite(matrix):
    """Symmetric Schur complements, in the ordered quadratic field."""
    a = [row[:] for row in matrix]
    n = len(a)
    require(
        all(len(r) == n for r in a)
        and all(a[i][j] == a[j][i] for i in range(n) for j in range(i)),
        "Gram symmetry",
    )
    for k in range(n):
        require(a[k][k].sign() > 0, f"Gram pivot {k}")
        for i in range(k + 1, n):
            q = a[i][k] / a[k][k]
            for j in range(i, n):
                a[i][j] -= q * a[k][j]
                a[j][i] = a[i][j]


def enclosure(x, places=9):
    s = 10**places
    k = x.floor_scaled(s)

    def number(v):
        return f"{'-' if v < 0 else ''}{abs(v) // s}.{abs(v) % s:0{places}d}"

    left = "[" if x == K(k, 0, s) else "("
    return f"{left}{number(k)}, {number(k + 1)})"

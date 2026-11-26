#!/usr/bin/env python3
"""Outward scalar interval arithmetic for the critical-profile certificate.

Extracted arithmetic only; no cap evaluator or operator matrix is included.
This file never labels sampled diagnostics as continuum certificates.
"""
from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import math
from dataclasses import dataclass
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def down(x):
    # Enlarge a binary64 result by one representable value toward -infinity.
    return math.nextafter(x, -math.inf)


def up(x):
    # The matching enlargement supplies an outward upper endpoint.
    return math.nextafter(x, math.inf)


def rational_bounds(q):
    q = Fraction(q)
    x = float(q)
    # Compare against the exact dyadic value of x, so rational-to-float
    # conversion is widened only on the side that rounded inward.
    f = Fraction.from_float(x)
    return (down(x) if f > q else x, up(x) if f < q else x)


@dataclass(frozen=True)
class IV:
    __slots__ = ('lo', 'hi')
    lo: float
    hi: float

    def __post_init__(self):
        if math.isnan(self.lo) or math.isnan(self.hi) or self.lo > self.hi:
            raise ArithmeticError(f"Invalid interval {self.lo}, {self.hi}")

    @staticmethod
    def exact(q):
        return IV(*rational_bounds(q))

    @staticmethod
    def hull(*values):
        vv = [as_iv(v) for v in values]
        return IV(min(v.lo for v in vv), max(v.hi for v in vv))

    def __add__(self, other):
        other = as_iv(other)
        return IV(down(self.lo + other.lo), up(self.hi + other.hi))

    __radd__ = __add__

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_iv(other))

    def __rsub__(self, other):
        return as_iv(other) - self

    def __mul__(self, other):
        other = as_iv(other)
        pp = (self.lo*other.lo, self.lo*other.hi,
              self.hi*other.lo, self.hi*other.hi)
        return IV(down(min(pp)), up(max(pp)))

    __rmul__ = __mul__

    def reciprocal(self):
        if self.lo <= 0 <= self.hi:
            raise ArithmeticError(f"Division by interval containing zero: {self}")
        return IV(down(1/self.hi), up(1/self.lo))

    def __truediv__(self, other):
        return self * as_iv(other).reciprocal()

    def __rtruediv__(self, other):
        return as_iv(other) * self.reciprocal()

    def __pow__(self, n):
        if not isinstance(n, int):
            raise TypeError("Only integer interval powers are supported")
        if n < 0:
            return (self.reciprocal())**(-n)
        if n == 0:
            return IV(1.0, 1.0)
        if n == 1:
            return self
        if n == 2:
            aa, bb = self.lo*self.lo, self.hi*self.hi
            # A zero-crossing interval has square lower bound exactly zero.
            lower = 0.0 if self.lo <= 0 <= self.hi else down(min(aa, bb))
            return IV(lower, up(max(aa, bb)))
        half = self**(n//2)
        result = half**2
        return result*self if n % 2 else result

    def absmax(self):
        return max(abs(self.lo), abs(self.hi))

    def intersect(self, other):
        other = as_iv(other)
        return IV(max(self.lo, other.lo), min(self.hi, other.hi))

    def nonnegative(self):
        if self.hi < 0:
            raise ArithmeticError("An allegedly nonnegative quantity is negative")
        return IV(max(0.0, self.lo), self.hi)

    def log(self):
        if self.lo <= 0:
            raise ArithmeticError(f"Log of nonpositive interval: {self}")
        return IV(_log_point(self.lo).lo, _log_point(self.hi).hi)

    def exp(self):
        return IV(_exp_point(self.lo).lo, _exp_point(self.hi).hi)

    def to_json(self):
        return [self.lo, self.hi]


def as_iv(x):
    if isinstance(x, IV):
        return x
    # A float is interpreted as its exact binary rational value.
    return IV.exact(x)


@lru_cache(maxsize=300000)
def _log_point(x):
    # Bracket the exact logarithm by the decimal neighbors of Decimal's
    # correctly rounded value, then convert outward to binary64 endpoints.
    with localcontext() as ctx:
        ctx.prec = 30
        y = Decimal.from_float(x).ln()
        lo, hi = Fraction(y.next_minus()), Fraction(y.next_plus())
    return IV(rational_bounds(lo)[0], rational_bounds(hi)[1])


@lru_cache(maxsize=10000)
def _exp_point(x):
    # Enclose the exact exponential with the same decimal-neighbor
    # construction before converting to binary64.
    with localcontext() as ctx:
        ctx.prec = 30
        y = Decimal.from_float(x).exp()
        lo, hi = Fraction(y.next_minus()), Fraction(y.next_plus())
    return IV(rational_bounds(lo)[0], rational_bounds(hi)[1])


def _atan_inverse(q, terms):
    # For these q>1, the exact alternating-series remainder lies between
    # zero and the first omitted term, with that term's sign.
    total = sum((Fraction((-1)**j, (2*j+1)*q**(2*j+1))
                 for j in range(terms)), Fraction())
    nxt = Fraction((-1)**terms, (2*terms+1)*q**(2*terms+1))
    return min(total, total+nxt), max(total, total+nxt)


def pi_interval():
    # Machin's identity: pi = 16*atan(1/5) - 4*atan(1/239).
    lo5, hi5 = _atan_inverse(5, 50)
    lo239, hi239 = _atan_inverse(239, 15)
    return IV(rational_bounds(16*lo5-4*hi239)[0],
              rational_bounds(16*hi5-4*lo239)[1])


PI = pi_interval()
ZERO = IV(0.0, 0.0)
ONE = IV(1.0, 1.0)



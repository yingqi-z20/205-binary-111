"""Construct the fixed mask from mask.tex and represent a target residue.

All integer arithmetic.  With no arguments, run small exact regression tests.
Example: python3 mask_cover.py 2027 3 3 5
"""
from dataclasses import dataclass
from math import prod
import sys


def signed_bits(number):
    """Return nonadjacent (position, sign) pairs for a positive integer."""
    digits = []
    pos = 0
    while number:
        if number & 1:
            sign = 2 - number % 4
            digits.append((pos, sign))
            number -= sign
        pos += 1
        number //= 2
    return digits


@dataclass(frozen=True)
class Step:
    period: int
    previous: int
    # powers[j] encodes the entire shifted term 2^(j+h)*previous
    powers: tuple


class Cover:
    def __init__(self, periods):
        periods = tuple(periods)
        if not periods or any(p < 2 for p in periods):
            raise ValueError("Give one or more integers p >= 2.")
        self.periods = periods
        self.steps = []
        self.modulus = 1
        self.mask = self.offset = 0
        width = end = 0
        for index, p in enumerate(periods):
            width += p
            terms = signed_bits(self.modulus)
            assert len(terms) <= 2**index
            assert sum(sign << e for e, sign in terms) == self.modulus
            forbidden = {e - f + t for e, _ in terms for f, _ in terms
                         for t in (-1, 0, 1) if e - f + t > 0}
            colors = []
            for j in range(p):
                used = {colors[j-d] for d in forbidden if d <= j}
                colors.append(next(c for c in range(len(used)+1) if c not in used))
            assert max(colors) + 1 <= 3*4**index + 1
            shifts = []
            for _ in range(max(colors)+1):
                shift = ((end + p - 1)//p)*p
                shifts.append(shift)
                end = shift + width + 1  # Leave one empty bit.
            powers = []
            for j, color in enumerate(colors):
                place = j + shifts[color]
                powers.append(self.modulus << place)
                for e, sign in terms:
                    bit = 1 << (place + e)
                    if self.mask & (bit | (bit << 1) | (bit >> 1)):
                        raise AssertionError("overlapping or adjacent bits")
                    self.mask |= bit
                    if sign < 0:
                        self.offset |= bit
            self.steps.append(Step(p, self.modulus, tuple(powers)))
            self.modulus *= (1 << p) - 1
        assert self.mask.bit_length() <= 4**(len(periods)+1)*sum(periods)

    def representative(self, residue):
        result = self.offset
        for step in self.steps:
            factor = (1 << step.period) - 1
            diff, err = divmod(residue-result, step.previous)
            assert not err
            digit = diff % factor
            result += sum(term for j, term in enumerate(step.powers)
                          if (digit >> j) & 1)
            assert (result-residue) % (step.previous*factor) == 0
            assert result >= 0 and (result & ~self.mask) == 0
        assert (result-residue) % self.modulus == 0
        assert result & (result >> 1) == 0
        return result


def run_tests():
    if not __debug__:
        raise RuntimeError("Run without the -O option.")
    for periods in [(2,), (3,3), (2,4,6), (3,3,5), (2,2,2,2,2), (5,4,3,2)]:
        c = Cover(periods)
        assert c.modulus == prod(2**p-1 for p in periods)
        assert len({c.representative(r) % c.modulus
                    for r in range(c.modulus)}) == c.modulus
        print(periods, "modulus", c.modulus, "bits", c.mask.bit_length(),
              "all residues verified")
    for periods in [(83,89,97,103), (91,91,91,91), tuple(range(2,10))]:
        c = Cover(periods)
        for r in [0, 1, -1, 205, c.modulus//2, 17**173]:
            c.representative(r)
        print(periods, "mask bits", c.mask.bit_length(), "spot checks verified")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        run_tests()
    else:
        target, *periods = map(int, sys.argv[1:])
        cover = Cover(periods)
        value = cover.representative(target)
        print("modulus", cover.modulus, "residue", target % cover.modulus)
        print("mask", format(cover.mask, "b"))
        print("word", format(value, "b"))

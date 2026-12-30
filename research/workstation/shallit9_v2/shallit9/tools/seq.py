"""Shallit Open Problem 9: the sequence.

Fixed point (starting with 1) of the 2-uniform morphism
    1 -> 12, 2 -> 23, 3 -> 14, 4 -> 32
over the integers {1, 2, 3, 4}. Indexing starts at a_0 = 1:
    1 2 2 3 2 3 1 4 2 3 1 4 1 2 3 2 ...

Usage:
    python3 seq.py 32          # print the first 32 terms
"""
import sys

MORPHISM = {1: (1, 2), 2: (2, 3), 3: (1, 4), 4: (3, 2)}
EXPECTED_PREFIX = "1223231423141232"  # from Shallit's slide 35


def prefix(length: int) -> list[int]:
    """Return a_0 .. a_{length-1}."""
    w = [1]
    while len(w) < length:
        w = [c for x in w for c in MORPHISM[x]]
    return w[:length]


def term(i: int) -> int:
    """a_i computed from the binary digits of i (the sequence is 2-automatic)."""
    state = 1
    for bit in bin(i)[2:]:
        state = MORPHISM[state][int(bit)]
    return state if i > 0 else 1


def _self_test() -> None:
    p = prefix(4096)
    assert "".join(map(str, p[:16])) == EXPECTED_PREFIX, "prefix does not match Shallit's slide"
    assert all(term(i) == p[i] for i in range(4096)), "automaton and morphism disagree"


_self_test()

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    print(" ".join(map(str, prefix(n))))

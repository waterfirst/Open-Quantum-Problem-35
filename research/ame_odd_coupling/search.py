"""Construct a qubit mixture for coupling to a polynomial AME parent."""
from collections import Counter
from itertools import combinations
from math import comb, isqrt
import json

# Binary symplectic encoding of Hermitian Pauli words. Bit i is X, bit 32+i is Z.
STRIDE = 32
LOW = (1 << STRIDE) - 1

def swap(x):
    return ((x & LOW) << STRIDE) | (x >> STRIDE)

def anticommutes(a, b):
    return (swap(a) & b).bit_count() % 2

def weight(x):
    return ((x | (x >> STRIDE)) & LOW).bit_count()

def span(basis):
    words = [0]
    for g in basis:
        words += [x ^ g for x in words]
    return words

def reduce_word(x, pivots):
    for p in sorted(pivots, reverse=True):
        if (x >> p) & 1:
            x ^= pivots[p]
    return x

def basis_of(words):
    pivots = {}
    for x in words:
        r = reduce_word(x, pivots)
        if r:
            pivots[r.bit_length() - 1] = r
    return list(pivots.values())

def quotient_basis(gens, n):
    centralizer = [1 << (i + offset) for i in range(n) for offset in (0, STRIDE)]
    for g in gens:
        pivot = next(x for x in centralizer if anticommutes(x, g))
        centralizer = [x ^ pivot if anticommutes(x, g) else x for x in centralizer if x != pivot]
    pivots = {x.bit_length() - 1: x for x in basis_of(gens)}
    logical = basis_of(reduce_word(x, pivots) for x in centralizer)
    assert len(logical) == 2 * (n - len(gens))
    return logical

def seed18():
    # Appendix B.2, equation (13) of arXiv:2611.17216. Symbols 1,2,3 are 1,w,w^2.
    blocks = ((2,0,0,1,0,1),(0,1,2,2,2,2),(3,3,1,1,1,1))
    times_w = (0,2,3,1)
    out = []
    for shift in range(6):
        word = [block[(i-shift)%6] for block in blocks for i in range(6)]
        for row in (word, [times_w[x] for x in word]):
            out.append(sum(((x&1) << i) | ((x>>1) << (STRIDE+i)) for i,x in enumerate(row)))
    assert len(basis_of(out)) == 12 and all(not anticommutes(x,y) for x,y in combinations(out,2))
    return out

def good_cosets(gens, n, target):
    words = span(gens)
    return [x for x in span(quotient_basis(gens,n))[1:] if all(weight(x^y)>=target for y in words)]

def shorten(gens, position):
    def remove_bit(a):
        return ((a>>(position+1))<<position) | (a & ((1<<position)-1))
    return basis_of(remove_bit(x&LOW) | (remove_bit(x>>STRIDE)<<STRIDE)
                    for x in span(gens) if not (x>>(STRIDE+position))&1)

def graph_basis_extension(gens,n):
    """Complete the commuting generators. Logical sign sectors specify ordered pure branches."""
    extended = list(gens)
    while len(extended)<n:
        extended.append(quotient_basis(extended,n)[0])
    assert len(basis_of(extended))==n and all(not anticommutes(x,y) for x,y in combinations(extended,2))
    return extended[len(gens):]

def main():
    seed = seed18()
    assert min(map(weight,span(seed)[1:]))==10
    # Three inequivalent block representatives suffice for the attempted shortenings.
    # Rotate six coordinates together within each block and multiply by w globally.
    trials = {}
    for site in (0,6,12):
        gens = shorten(seed,site)
        assert len(gens)==11 and min(map(weight,span(gens)[1:]))>=9
        extensions = good_cosets(gens,17,9)
        trials[site] = len(extensions)
    # Extend by one qubit, preserving each original generator. New logical words
    # paired with X or Z at the last site must have old weight at least nine.
    good = good_cosets(seed,18,9)
    set_good = set(good)
    pair = next(((x,y) for x,y in combinations(good,2) if (x^y) in set_good and anticommutes(x,y)), None)
    extra = []
    if pair:
        extra = [pair[0] | (1<<18), pair[1] | (1<<(STRIDE+18))]
    elif good:
        extra = [good[0] | (1<<18)]
    gens = seed+extra
    assert len(basis_of(gens))==len(gens) and all(not anticommutes(x,y) for x,y in combinations(gens,2))
    hist = Counter(map(weight,span(gens)))
    assert hist[0]==1 and min(w for w in hist if w)>9
    branches = 1 << (19-len(gens))
    q = next(p for p in range(max(20,branches),2*max(20,branches)) if all(p%j for j in range(2,isqrt(p)+1)))
    # With a fixed constant the nine retained evaluations use powers 1..9.
    # The ten complementary evaluations use powers 0..9, including the constant.
    # Both matrices are Vandermonde, with an extra row factor in the first.
    points = tuple(range(1, 20))
    def check_minors(size, include_point_factor):
        checked = 0
        def visit(start, chosen, determinant):
            nonlocal checked
            if len(chosen) == size:
                assert determinant % q != 0
                checked += 1
                return
            stop = len(points) - (size - len(chosen)) + 1
            for index in range(start, stop):
                x = points[index]
                value = determinant * (x if include_point_factor else 1)
                for y in chosen:
                    value = (value * (x-y)) % q
                visit(index+1, chosen+(x,), value)
        visit(0, (), 1)
        return checked
    cuts = check_minors(9, True)
    complements = check_minors(10, False)
    assert cuts == complements == comb(19, 9)
    print(json.dumps(dict(N=19,q=q,d=2*q,branch_count=branches,weight_histogram=dict(sorted(hist.items())),
                         generators=gens,logical_basis=graph_basis_extension(gens,19),
                         verified_nine_site_subsets=cuts,verified_ten_site_complements=complements,
                         extendible_cosets_17=trials,
                         good_cosets_on_18=len(good)),indent=2))

if __name__=='__main__':
    main()

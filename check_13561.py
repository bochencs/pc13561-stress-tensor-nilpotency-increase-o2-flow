"""Direct free-field C2 calculation for simultaneous sign invariants."""
from collections import defaultdict
from fractions import Fraction
from math import comb, factorial


# A letter (s,j) denotes d^j X_s/j!. Species 0,1 and 6,7 are symplectic bosons.
# Consecutive pairs 2,3 and 4,5 are symplectic fermions. Contractions in
# the order even,odd species within a pair have positive leading coefficient.
FERMIONS = frozenset((2,3,4,5))


def canonical(word):
    odd = [x for x in word if x[0] in FERMIONS]
    if len(set(odd)) != len(odd):
        return 0, ()
    swaps = sum(x > y for i, x in enumerate(odd) for y in odd[i+1:])
    return (-1)**swaps, tuple(sorted(word))


def charge(word):
    return tuple(sum(1 - 2*(s%2) for s,j in word if s//2 == i) for i in range(4))


def basis(species, degree):
    # Degree is twice conformal weight.
    alphabet = [(s, j, 1+(s in FERMIONS)+2*j)
                for s in species for j in range(1+degree//2)]

    def enumerate_words(remaining, start, prefix):
        if not remaining:
            if len(prefix)%2 == 0:
                yield prefix
            return
        for i in range(start, len(alphabet)):
            s,j,d = alphabet[i]
            if d <= remaining:
                yield from enumerate_words(remaining-d, i+(s in FERMIONS), prefix+((s,j),))
    return list(enumerate_words(degree, 0, ()))


def normal_mode(left, right, power):
    """Coefficient of z^power in Y(left,z)right from Wick contraction."""
    result = defaultdict(int)

    def expand(word, residual, created, remaining, coeff):
        if not word:
            if remaining == 0:
                sign, final = canonical(created + residual)
                if sign:
                    result[final] += sign * coeff
            return
        s,j = word[0]
        for step in range(remaining+1):
            expand(word[1:], residual, created+((s,j+step),),
                   remaining-step, coeff*comb(j+step, j))

    def contract(todo, kept, residual, remaining, coeff):
        if not todo:
            expand(kept, residual, (), remaining, coeff)
            return
        s,j = todo[-1]
        contract(todo[:-1], ((s,j),)+kept, residual, remaining, coeff)
        order = 1 + (s in FERMIONS)
        for index, (t,k) in enumerate(residual):
            if t != s^1:
                continue
            sign = (-1)**(j+s)
            if s in FERMIONS:
                sign *= (-1)**sum(u in FERMIONS for u,_ in kept+residual[:index])
            value = factorial(order+j+k-1)//(factorial(j)*factorial(k))
            contract(todo[:-1], kept, residual[:index]+residual[index+1:],
                     remaining+order+j+k, coeff*sign*value)

    contract(left, (), right, power, 1)
    return {key:value for key,value in result.items() if value}


def stress(species):
    # Twice the conformal vector. The factor two removes fractional coefficients.
    terms = {}
    for s in species:
        if s%2:
            continue
        if s in FERMIONS:
            terms[((s,0), (s+1,0))] = -2
        else:
            terms[((s,0), (s+1,1))] = 1
            terms[((s,1), (s+1,0))] = -1
    return terms


def add_scaled(row, source, scalar):
    for key, value in source.items():
        entry = row.get(key,0) + scalar*value
        if entry:
            row[key] = entry
        else:
            row.pop(key,None)


def multiply_stress(species, row):
    by_wick = {}
    by_virasoro = {}
    for word, value in row.items():
        for term, coeff in stress(species).items():
            add_scaled(by_wick, normal_mode(term, word, 0), coeff*value)
            sign, final = canonical(term + word)
            if sign:
                add_scaled(by_virasoro, {final:sign}, coeff*value)
        for idx,(s,j) in enumerate(word):
            if s not in species:
                continue
            sign, final = canonical(word[:idx]+((s,j+2),)+word[idx+1:])
            if sign:
                add_scaled(by_virasoro, {final:sign}, value*(3-(s in FERMIONS)+2*j))
    assert by_wick == by_virasoro
    return by_wick


def lower_bound_functional(species, power):
    """Values on ordered words in Sections 5 and 6 of the proof."""
    p, m = (2,0), (3,0)
    if species == (2,3) and power == 4:
        result = {((2,i),(3,6-i)):(-1)**i*comb(6,i) for i in range(7)}
        result.update({
            (p,(2,1),m,(3,3)):-16, (p,(2,1),(3,1),(3,2)):-12,
            (p,(2,2),m,(3,2)):30, (p,(2,3),m,(3,1)):-16,
            ((2,1),(2,2),m,(3,1)):-12,
        })
        return result, -360
    if power == 2 and {0,1,2,3}.issubset(species):
        result = {((2,2),m):1, ((2,1),(3,1)):-2, (p,(3,2)):1}
        for s in (0,6):
            if s in species:
                result[tuple(sorted(((s,1),(s+1,0),p,m)))] = -1
                result[tuple(sorted(((s,0),(s+1,1),p,m)))] = 1
        return result, -len(species)
    return {}, 0


def check(species, power):
    degree = 4*power
    states = [basis(species,d) for d in range(degree+1)]
    neutral = (0,0,0,0)
    words = [w for w in states[degree] if charge(w)==neutral]
    order = {w:i for i,w in enumerate(sorted(words,key=lambda w:(-len(w),w)))}
    pivots = {}

    def reduce_row(row):
        while row:
            lead = min(row,key=order.__getitem__)
            if lead not in pivots:
                break
            add_scaled(row, pivots[lead], -row[lead])
        return row

    target = {():1}
    for _ in range(power):
        target = multiply_stress(species, target)
    functional, expected = lower_bound_functional(species, power)
    assert sum(functional.get(w,0)*v for w,v in target.items()) == expected * 2**power
    count = 0
    for d in range(1,degree-1):
        partners = defaultdict(list)
        for b in states[degree-2-d]:
            partners[tuple(-x for x in charge(b))].append(b)
        for a in states[d]:
            for b in partners[charge(a)]:
                row = normal_mode(a,b,1)
                assert not sum(functional.get(w,0)*v for w,v in row.items())
                count += 1
                if reduce_row(row):
                    key = min(row,key=order.__getitem__)
                    entry = row[key]
                    pivots[key] = {w:Fraction(v,entry) for w,v in row.items()}
    remainder = reduce_row(target)
    print(species, "power", power, "neutral words", len(words), "C2 pairs", count,
          "rank",len(pivots),"zero",not remainder)
    return not remainder


if __name__ == "__main__":
    for species, n in [((2,3),5), ((2,3,4,5),5), ((0,1),3), ((0,1,2,3),3),
                       ((0,1,2,3,6,7),3)]:
        assert not check(species,n-1)
        assert check(species,n)

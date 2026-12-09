#!/usr/bin/env python3
"""Low-density series of kappa(p) for site percolation on the triangular lattice.

Standard library only.  Usage:  python3 series.py [NMAX] [output.json]
Enumerates fixed site animals (connected sets, counted up to translation) of
size <= NMAX with Redelmeier's algorithm, records the site perimeter |dA|, and
expands  kappa(p) = sum_A p^{|A|} (1-p)^{|dA|}  (one term per translation
class; this is E_p[|C(0)|^{-1}; 0 occupied, C(0) finite] for p < 1/2) to
order p^NMAX.  The result is compared with phi(p) + kappa(1-p), where
phi(p) = p - 3p^2 + 2p^3 and kappa(1-p) is expanded from the animals whose
perimeter is <= NMAX (high-density side), as a check of the conventions.
Lattice: oblique coordinates, neighbours +-(1,0), +-(0,1), +-(1,-1).
"""
import json, sys
from math import comb

NB = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]

def redelmeier(nmax):
    """yield (size, perimeter) for every fixed animal of size <= nmax."""
    def allowed(c):
        x, y = c
        return y > 0 or (y == 0 and x >= 0)
    out = []
    def rec(animal, untried, seen):
        # animal: list of cells; untried: list of candidate cells; seen: set of cells ever added to untried
        untried = list(untried)
        while untried:
            c = untried.pop()
            animal.append(c)
            n = len(animal)
            aset = set(animal)
            perim = set()
            for (x, y) in animal:
                for dx, dy in NB:
                    d = (x + dx, y + dy)
                    if d not in aset:
                        perim.add(d)
            out.append((n, len(perim)))
            if n < nmax:
                new = []
                for dx, dy in NB:
                    d = (c[0] + dx, c[1] + dy)
                    if allowed(d) and d not in seen:
                        new.append(d)
                rec(animal, untried + new, seen | set(new))
            animal.pop()
    rec([], [(0, 0)], {(0, 0)})
    return out

def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    outp = sys.argv[2] if len(sys.argv) > 2 else None
    data = redelmeier(nmax)
    counts = [0] * (nmax + 1)
    by_np = {}
    for n, b in data:
        counts[n] += 1
        by_np[(n, b)] = by_np.get((n, b), 0) + 1
    # low-density expansion of kappa(p) to order nmax
    coef = [0] * (nmax + 1)
    for (n, b), m in by_np.items():
        for k in range(0, nmax - n + 1):          # (1-p)^b = sum_k C(b,k)(-p)^k
            coef[n + k] += m * comb(b, k) * (-1) ** k
    # high-density side: kappa(1-p) = sum_A (1-p)^{|A|} p^{|dA|}; only animals with |dA| <= nmax
    # contribute to order p^nmax.  We use the enumerated animals; minimal perimeters by size are
    # reported so that one can see no animal of size <= nmax beyond size 2 has perimeter <= nmax.
    minper = {}
    for (n, b) in by_np:
        minper[n] = min(minper.get(n, 10 ** 9), b)
    coef_hi = [0] * (nmax + 1)
    for (n, b), m in by_np.items():
        if b <= nmax:
            for k in range(0, nmax - b + 1):      # (1-p)^n
                coef_hi[b + k] += m * comb(n, k) * (-1) ** k
    phi = [0, 1, -3, 2] + [0] * (nmax - 3)
    rhs = [phi[i] + coef_hi[i] for i in range(nmax + 1)]
    res = {
        "nmax": nmax,
        "fixed_animal_counts_size_1..nmax": counts[1:],
        "OEIS_A001207_first_terms": [1, 3, 11, 44, 186, 814, 3652, 16689],
        "kappa_low_density_coefficients_p^0..p^nmax": coef,
        "min_perimeter_by_size": {str(k): v for k, v in sorted(minper.items())},
        "phi_plus_kappa(1-p)_coefficients_p^0..p^nmax": rhs,
        "agree": coef == rhs,
    }
    txt = json.dumps(res, indent=1)
    if outp:
        open(outp, "w").write(txt + "\n")
    print(txt)

if __name__ == "__main__":
    main()

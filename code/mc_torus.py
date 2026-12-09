#!/usr/bin/env python3
"""Monte Carlo on the L x L triangular-lattice torus (standard library only).

Usage: python3 mc_torus.py L SAMPLES SEED p1 [p2 ...] [--out file.json]
For each sample one array of i.i.d. uniforms U_v is drawn and site v is occupied at
parameter p iff U_v < p (monotone coupling of all listed p).  For each p we record
  * the number of occupied clusters per site of the torus (estimates kappa(p);
    on the torus the finite-size correction at p = 1/2 is of order L^{-2}),
  * the average over vacant sites v of N(v) = number of distinct occupied
    clusters containing a neighbour of v.  Since N(v) does not depend on the state
    of v, this estimates E_p[N_L(0)], and 1 - E_p[N_L(0)] is exactly the derivative
    of the expected torus cluster density (Step 2 in the proof of Lemma 2.4 of the paper).
Lattice: oblique coordinates, neighbours +-(1,0), +-(0,1), +-(1,-1).
"""
import json, random, sys, time

def run(L, p_list, rng):
    n = L * L
    U = [rng.random() for _ in range(n)]
    out = {}
    for p in p_list:
        occ = bytearray(1 if u < p else 0 for u in U)
        parent = list(range(n))
        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        merges = 0
        nocc = 0
        for y in range(L):
            row = y * L
            up = ((y + 1) % L) * L
            down = ((y - 1) % L) * L
            for x in range(L):
                i = row + x
                if not occ[i]:
                    continue
                nocc += 1
                xr = x + 1 if x + 1 < L else 0
                for j in (row + xr, up + x, down + xr):   # (1,0), (0,1), (1,-1)
                    if occ[j]:
                        a = find(i); b = find(j)
                        if a != b:
                            parent[a] = b
                            merges += 1
        clusters = nocc - merges
        # N(v) for vacant v
        totN = 0
        nvac = 0
        for y in range(L):
            row = y * L
            up = ((y + 1) % L) * L
            down = ((y - 1) % L) * L
            for x in range(L):
                i = row + x
                if occ[i]:
                    continue
                nvac += 1
                xr = x + 1 if x + 1 < L else 0
                xl = x - 1 if x > 0 else L - 1
                roots = set()
                for j in (row + xr, up + x, up + xl, row + xl, down + x, down + xr):
                    if occ[j]:
                        roots.add(find(j))
                totN += len(roots)
        out[p] = (clusters / n, totN / nvac if nvac else float("nan"))
    return out

def mean_se(v):
    m = sum(v) / len(v)
    if len(v) < 2:
        return m, float("nan")
    var = sum((x - m) ** 2 for x in v) / (len(v) - 1)
    return m, (var / len(v)) ** 0.5

def main():
    args = sys.argv[1:]
    outp = None
    if "--out" in args:
        k = args.index("--out"); outp = args[k + 1]; args = args[:k] + args[k + 2:]
    L, S, seed = int(args[0]), int(args[1]), int(args[2])
    ps = [float(a) for a in args[3:]]
    rng = random.Random(seed)
    kap = {p: [] for p in ps}; NN = {p: [] for p in ps}
    diffs = []
    t0 = time.time()
    for s in range(S):
        r = run(L, ps, rng)
        for p in ps:
            kap[p].append(r[p][0]); NN[p].append(r[p][1])
        if len(ps) == 2:
            diffs.append(r[ps[1]][0] - r[ps[0]][0])
    res = {"L": L, "samples": S, "seed": seed, "seconds": time.time() - t0, "p": {}}
    for p in ps:
        m, se = mean_se(kap[p]); mN, seN = mean_se(NN[p])
        res["p"][str(p)] = {"kappa_torus_mean": m, "kappa_torus_se": se,
                            "E_N_mean": mN, "E_N_se": seN, "1-E_N": 1 - mN}
    if diffs:
        m, se = mean_se(diffs)
        a, b = ps
        res["coupled_difference"] = {"p_hi": b, "p_lo": a, "kappa(p_hi)-kappa(p_lo)": m, "se": se,
                                     "phi(p_hi)": b - 3 * b * b + 2 * b ** 3}
    txt = json.dumps(res, indent=1)
    if outp:
        open(outp, "w").write(txt + "\n")
    print(txt)

if __name__ == "__main__":
    main()

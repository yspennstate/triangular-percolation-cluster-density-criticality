#!/usr/bin/env python3
"""Monte Carlo illustration of Lemma 4.2 at p = 1/2 (standard library only).

Usage: python3 mc_large_clusters.py N SAMPLES SEED R1 [R2 ...] [--out file.json]
Critical site percolation on the triangular lattice restricted to the N x N box
(oblique coordinates, neighbours +-(1,0), +-(0,1), +-(1,-1), free boundary).
Each cluster is marked at its least site in row-major order (a translation-
equivariant choice).  For each R we count clusters whose mark lies in the
central box [N/4, 3N/4)^2 and whose sup-norm diameter (in oblique coordinates)
is at least R, and divide by the area of the central box; by Lemma 4.1 of the paper
(the mark identity) this estimates kappa_{>=R}(1/2).  We report R^2 times the estimate.
Clusters that reach the boundary of the N x N box are counted with their
truncated diameter; such a cluster has a site in the central box and one on the
boundary, so its diameter is at least N/4 > R for the R used here.
"""
import json, random, sys, time

def sample(N, Rs, rng):
    n = N * N
    occ = bytearray(1 if rng.random() < 0.5 else 0 for _ in range(n))
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for y in range(N):
        row = y * N
        for x in range(N):
            i = row + x
            if not occ[i]:
                continue
            nbrs = []
            if x + 1 < N:
                nbrs.append(i + 1)
            if y + 1 < N:
                nbrs.append(i + N)
            if x + 1 < N and y > 0:
                nbrs.append(i - N + 1)
            for j in nbrs:
                if occ[j]:
                    a = find(i); b = find(j)
                    if a != b:
                        if a < b:
                            parent[b] = a
                        else:
                            parent[a] = b
    xmin = {}; xmax = {}; ymin = {}; ymax = {}; mark = {}
    for y in range(N):
        row = y * N
        for x in range(N):
            i = row + x
            if not occ[i]:
                continue
            r = find(i)
            if r not in mark:
                mark[r] = i; xmin[r] = xmax[r] = x; ymin[r] = ymax[r] = y
            else:
                if x < xmin[r]: xmin[r] = x
                if x > xmax[r]: xmax[r] = x
                if y > ymax[r]: ymax[r] = y
    lo, hi = N // 4, 3 * N // 4
    counts = {R: 0 for R in Rs}
    for r, m in mark.items():
        mx, my = m % N, m // N
        if lo <= mx < hi and lo <= my < hi:
            d = max(xmax[r] - xmin[r], ymax[r] - ymin[r])
            for R in Rs:
                if d >= R:
                    counts[R] += 1
    area = (hi - lo) ** 2
    return {R: counts[R] / area for R in Rs}

def main():
    args = sys.argv[1:]
    outp = None
    if "--out" in args:
        k = args.index("--out"); outp = args[k + 1]; args = args[:k] + args[k + 2:]
    N, S, seed = int(args[0]), int(args[1]), int(args[2])
    Rs = [int(a) for a in args[3:]]
    rng = random.Random(seed)
    vals = {R: [] for R in Rs}
    t0 = time.time()
    for _ in range(S):
        r = sample(N, Rs, rng)
        for R in Rs:
            vals[R].append(r[R])
    res = {"N": N, "samples": S, "seed": seed, "p": 0.5, "seconds": None, "R": {}}
    for R in Rs:
        v = vals[R]; m = sum(v) / len(v)
        se = (sum((x - m) ** 2 for x in v) / (len(v) - 1) / len(v)) ** 0.5 if len(v) > 1 else float("nan")
        res["R"][str(R)] = {"kappa_geR": m, "se": se, "R2_kappa_geR": R * R * m, "R2_se": R * R * se}
    res["seconds"] = time.time() - t0
    txt = json.dumps(res, indent=1)
    if outp:
        open(outp, "w").write(txt + "\n")
    print(txt)

if __name__ == "__main__":
    main()

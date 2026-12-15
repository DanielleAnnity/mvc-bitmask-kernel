"""Minimum vertex cover sizes for a batch of small graphs (N <= 40).

cover = N - alpha, alpha the size of a maximum independent set, found by
  1. reductions: a vertex of degree <= 1, or of degree 2 with adjacent neighbours,
     joins the independent set; a vertex of degree 2 with non-adjacent neighbours is
     folded with them (alpha drops by exactly one);
  2. connected components, each solved apart;
  3. branch and bound on bitmasks: candidates are covered by cliques of G (a greedy
     colouring of the complement), peeled lazily up to the current target; a better
     independent set must then take a vertex outside them, and only those are branched.
"""
import os

# Vertices are numbered from 1 by bit_length: vertex v has bit B1[v] = 1 << (v - 1),
# so the highest vertex of a mask m is m.bit_length().  A1[v] is v's neighbourhood.
B1 = [0] + [1 << i for i in range(40)]


def solve_batch(data):
    # The rules fix the format: decimal labels 0..39, one space, LF after every line.
    # One dict lookup per edge line instead of two splits and two int() calls; each graph
    # is solved as soon as it is read.  Main.py is compiled on every run, so it stays lean.
    items = [(b"%d" % i, i + 1, B1[i + 1]) for i in range(40)]
    table = {}
    for label, u, bu in items:
        prefix = label + b" "
        for suffix, v, bv in items:
            table[prefix + suffix] = (u, bv, v, bu)
    get = table.get
    lines = data.splitlines()
    p = 1
    out = []
    for _ in range(int(lines[0])):
        n, m = lines[p].split()
        n = int(n)
        m = int(m)
        p += 1
        A1 = [0] * (n + 1)
        for u, bv, v, bu in map(get, lines[p:p + m]):
            A1[u] |= bv
            A1[v] |= bu
        p += m
        out.append(solve(n, A1))
    return out


def expand(P, best, A1, L, B1=B1):
    """Return max(best, alpha(G[P])) for any P; the root passes best = 0.

    Each subtracted bit belongs to the mask. In a clique we always pick the
    highest bit of U, then the highest bit of Q. Only lower neighbours matter
    for each intersection. Branches still consult the full adjacency A1.
    P - U is always covered by `used` disjoint cliques of G, and an independent set takes
    at most one vertex of each, so once used == best a better set needs a vertex of U.
    Cliques are peeled lazily: only as many as the target needs, more when it rises.
    """
    if not best:
        # caught up with the target: a greedy independent set is the first incumbent
        R = P
        while R:
            v = R.bit_length()
            R -= (R & A1[v]) + B1[v]
            best += 1
    U = P
    used = 0
    while U:
        # B1[0] and L[0] are zero, so a second peel on empty U is harmless.
        stop = best - 1
        while used < stop:
            v = U.bit_length()
            U -= B1[v]
            Q = U & L[v]
            while Q:
                v = Q.bit_length()
                U -= B1[v]
                Q &= L[v]
            v = U.bit_length()
            U -= B1[v]
            Q = U & L[v]
            while Q:
                v = Q.bit_length()
                U -= B1[v]
                Q &= L[v]
            if not U:
                return best
            used += 2
        if used == stop:
            v = U.bit_length()
            U -= B1[v]
            Q = U & L[v]
            while Q:
                v = Q.bit_length()
                U -= B1[v]
                Q &= L[v]
            if not U:
                return best
            used += 1
        # branch on the highest vertex of U: take it (target one less below), then drop it
        v = U.bit_length()
        b = B1[v]
        P -= b
        best = 1 + expand(P - (P & A1[v]), best - 1, A1, L)
        U -= b
    return best


def solve(n, A1, B1=B1):
    mask = (1 << n) - 1
    res = 0
    before = 0
    while before != mask:
        before = m = mask
        while m:
            v = m.bit_length()
            b = B1[v]
            m -= b
            a = A1[v] & mask
            d = a.bit_count()
            if d > 2:
                continue
            res += 1
            if d < 2 or A1[a.bit_length()] & (a & -a):
                # degree <= 1, or two adjacent neighbours: N[v] is a clique, take v
                mask -= a + b
            else:
                # degree 2, u and w apart: fold u, v, w into v (alpha drops by one)
                u = a.bit_length()
                w = (a - B1[u]).bit_length()
                mask -= a
                y = A1[v] = (A1[u] | A1[w]) & (mask - b)
                while y:
                    z = y.bit_length()
                    y -= B1[z]
                    A1[z] |= b  # removed vertices stay outside the active mask
            m &= mask
    # components: `left` holds the vertices not yet processed; once every one of them is
    # on the frontier they all belong to this component and the scan can stop
    while mask:
        left = mask
        front = B1[mask.bit_length()]
        while front and front != left:
            v = front.bit_length()
            left -= B1[v]
            front = (front | A1[v]) & left
        left -= front
        # For v <= 31 all lower bits fit in one 30-bit integer digit.
        L = [a & 1073741823 for a in A1[:32]] + A1[32:]
        res += expand(mask - left, 0, A1, L)
        mask = left
    return n - res


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(ind) if f.endswith(".in")][0]
    with open(os.path.join(ind, name), "rb") as f:
        out = solve_batch(f.read())
    with open(os.path.join(outd, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(map(str, out)) + "\n")


main()

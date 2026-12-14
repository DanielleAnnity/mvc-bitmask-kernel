"""Minimum vertex cover sizes for a batch of small graphs (N <= 40).

cover = N - alpha, alpha the size of a maximum independent set, found by
  1. reductions: a vertex of degree <= 1, or of degree 2 with adjacent neighbours,
     joins the independent set; a vertex of degree 2 with non-adjacent neighbours is
     folded with them (alpha drops by exactly one);
  2. connected components, each solved apart;
  3. branch and bound for a maximum clique of the complement (BBMC style) on bitmasks:
     a greedy colouring of the complement splits the candidates into cliques of G, and
     the number of classes bounds the independent set still to be found.
"""
import os

# Vertices are numbered from 1 by bit_length: vertex v has bit B1[v] = 1 << (v - 1),
# so the highest vertex of a mask m is m.bit_length().  A1[v] is v's neighbourhood.
B1 = [0] + [1 << i for i in range(64)]


def parse_small(data):
    vals = list(map(int, data.split()))
    t = vals[0]
    p = 1
    gs = []
    for _ in range(t):
        n = vals[p]
        m = vals[p + 1]
        p += 2
        A1 = [0] * (n + 1)
        it = iter(vals[p:p + 2 * m])
        for u, v in zip(it, it):
            if u != v:
                A1[u + 1] |= B1[v + 1]
                A1[v + 1] |= B1[u + 1]
        p += 2 * m
        gs.append((n, A1))
    return gs


def parse_big(data):
    # one dict lookup per edge line instead of two splits and two int() calls
    ds = [b"%d" % i for i in range(40)]
    table = {}
    for u in range(40):
        a = ds[u] + b" "
        bu = B1[u + 1]
        for v in range(40):
            if u != v:
                table[a + ds[v]] = (u + 1, B1[v + 1], v + 1, bu)
    get = table.__getitem__
    lines = data.split(b"\n")
    t = int(lines[0])
    p = 1
    gs = []
    for _ in range(t):
        n, m = lines[p].split()
        n = int(n)
        m = int(m)
        p += 1
        A1 = [0] * (n + 1)
        for u, bv, v, bu in map(get, lines[p:p + m]):
            A1[u] |= bv
            A1[v] |= bu
        p += m
        gs.append((n, A1))
    return gs


def mis_comp(A1, comp):
    """Maximum independent set size of G[comp] (comp has >= 2 vertices)."""
    best = 0
    P = comp
    while P:
        v = P.bit_length()
        best += 1
        P &= ~(A1[v] | B1[v])

    def expand(size, P, A1=A1, B1=B1):
        nonlocal best
        if size > best:
            best = size
        # colour classes up to k0 = best - size: if they hold all of P, no improvement
        U = P
        k0 = k = best - size
        while k:
            Q = U
            while Q:
                v = Q.bit_length()
                U ^= B1[v]
                Q &= A1[v]
            if not U:
                return
            k -= 1
        # the rest are coloured too; a vertex of colour c is tried only while size + c
        # can beat best, last colours first
        cls = []
        while U:
            Q = U
            c = 0
            while Q:
                v = Q.bit_length()
                c |= B1[v]
                Q &= A1[v]
            U ^= c
            cls.append(c)
        i = len(cls)
        col = k0 + i
        while i:
            i -= 1
            if size + col <= best:
                return
            c = cls[i]
            while c:
                v = c.bit_length()
                b = B1[v]
                c ^= b
                P ^= b
                NP = P & ~A1[v]
                if NP:
                    if NP & (NP - 1):
                        expand(size + 1, NP)
                    elif size + 2 > best:
                        best = size + 2
                elif size + 1 > best:
                    best = size + 1
                if size + col <= best:
                    return
            col -= 1

    expand(0, comp)
    return best


def solve(n, A1):
    mask = (1 << n) - 1
    res = 0
    while True:
        ch = False
        m = mask
        while m:
            v = m.bit_length()
            b = B1[v]
            m ^= b
            a = A1[v] & mask
            x = a & (a - 1)
            if x & (x - 1):
                continue
            res += 1
            if not x or A1[a.bit_length()] & (a & -a):
                # degree <= 1, or two adjacent neighbours: N[v] is a clique, take v
                mask &= ~(a | b)
            else:
                # degree 2, u and w apart: fold u, v, w into v (alpha drops by one)
                u = a.bit_length()
                w = (a & -a).bit_length()
                nx = (A1[u] | A1[w]) & mask & ~(a | b)
                A1[v] = nx
                keep = ~a
                y = nx
                while y:
                    z = y.bit_length()
                    y ^= B1[z]
                    A1[z] = (A1[z] & keep) | b
                mask &= keep
            m &= mask
            ch = True
        if not ch:
            break
    while mask:
        v = mask.bit_length()
        comp = fr = B1[v]
        while fr:
            nb = 0
            while fr:
                z = fr.bit_length()
                fr ^= B1[z]
                nb |= A1[z]
            fr = nb & mask & ~comp
            comp |= fr
        mask ^= comp
        if comp & (comp - 1):
            res += mis_comp(A1, comp)
        else:
            res += 1
    return n - res


def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in os.listdir(ind) if f.endswith(".in")][0]
    with open(os.path.join(ind, name), "rb") as f:
        data = f.read()
    gs = None
    # the line table costs ~0.3 ms to build and pays for itself from about 15 KB on
    if len(data) > 15000:
        try:
            gs = parse_big(data)
        except Exception:
            gs = None
    if gs is None:
        gs = parse_small(data)
    out = [solve(n, A1) for n, A1 in gs]
    with open(os.path.join(outd, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(map(str, out)) + "\n")


main()

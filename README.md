# mvc-bitmask-kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/DanielleAnnity/mvc-bitmask-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/DanielleAnnity/mvc-bitmask-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of graphs with up to 40 vertices, in pure
Python 3.13 (standard library only). The cover is N minus a maximum independent set:

1. **Reductions** — a vertex of degree ≤ 1, or of degree 2 whose neighbours are adjacent,
   joins the independent set; a degree-2 vertex with non-adjacent neighbours is folded
   with them (α drops by exactly one). Trees, paths and cycles vanish here.
2. **Components** are solved apart.
3. **Branch and bound** on bitmasks, `expand(P, best) = max(best, α(G[P]))`: cliques of G
   (greedy colour classes of the complement) are peeled off the candidates lazily, only
   as many as the current target needs. An independent set takes at most one vertex of
   each, so a better one must use a vertex outside them, and only those are branched;
   when the target rises, more cliques are peeled. Children get the target minus one.

Each edge line maps, with one dict lookup, to a big integer holding both directed bits
in a packed adjacency matrix (40-bit rows); a graph's lines are OR-ed together in C
(duplicates and reversed lines are harmless) and the rows are split out through a reused
byte buffer. Each graph is solved as soon as it is read. `main.py` is compiled on every
run, so it is kept short.

The lazy-peeling search and the leaner parse/component scan came from a consultation with
GPT 6.3 Astra (Codex CLI), measured at 0.85× the CPU time of the earlier full-colouring
BBMC on ten generated test families. A second consultation cut the cost of each search
node without changing the search: bits are cleared by subtraction, the clique peel uses
neighbour masks cut to the 30 low bits where only lower vertices can matter (one CPython
integer digit), and the peel takes two cliques a step (0.90× the CPU time of the previous
version on unseen generated families). A third consultation moved the parse into C (the
packed big-integer adjacency above), skips the reduction pass when no vertex has degree
≤ 2, and skips the exclude branch when the branch vertex has at most one neighbour left
(taking it is then optimal): about 2–3% less whole-process CPU. All these sessions are
part of the entry's transcripts.

## Run it

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

It reads the one `<id>.in` file in the input directory and writes `<id>.out`, one answer
per line.

---

<sub>Entered on [make.fun](https://make.fun/?ref=nt08tnd9&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>

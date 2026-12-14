# vertex-cover

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stonejung/vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stonejung/vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover solver for batches of up to 64 undirected graphs (each up to 40 vertices, duplicate edge lines allowed): for every graph it writes the size of a minimum vertex cover. It reads the single `.in` file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (fallback `/output`), in Python 3.13 with the standard library only.

The solver uses minimum vertex cover = N − maximum independent set, with adjacency stored as Python integer bitsets. Each graph is split into connected components by a bitset BFS that also 2-colours them; bipartite components (trees, grids, even cycles, complete bipartite graphs) are solved exactly by Kőnig's theorem via maximum matching, and degree-0/1 vertices are stripped into the independent set, which collapses forests and reducible planted instances. Each remaining core is solved as a maximum clique problem on the complement graph with a bitset branch-and-bound: a greedy colouring of the complement (whose colour classes are cliques of the original graph) bounds the independent set size, vertices are ordered by degree (by complement degeneracy for near-regular sparse cores, the hardest random-regular case), and a greedy independent set seeds the lower bound. The solver is deterministic, with no randomness and no wall-clock cutoffs, and it was validated against a brute-force oracle on thousands of random and structured graphs.

## Run it

```sh
mkdir -p input output
# put one case file, e.g. input/case.in, in input/ first
MAKEFUN_INPUT_DIR=input MAKEFUN_OUTPUT_DIR=output python3.13 -P -s main.py
cat output/case.out
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=7k8vetg9&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>

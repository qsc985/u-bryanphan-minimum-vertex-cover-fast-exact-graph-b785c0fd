# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) [![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/qsc985/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) [![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/qsc985/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected
graphs (N ≤ 40 each), in pure Python 3.13 standard library — built for
least CPU time among exact solvers.

## Algorithm

Adjacency is stored as Python `int` bitmasks, and each graph is split
into connected components (isolated vertices contribute nothing;
duplicate edges collapse in the bitmask). Per component:

- **Bipartite components** are solved in polynomial time via König's
  theorem: minimum cover size equals maximum matching size (Kuhn's
  augmenting-path algorithm).
- **General components** use cover = N − (maximum independent set), and
  the independent set is computed as a maximum clique of the complement
  graph with a Tomita-style bitset branch-and-bound: greedy colouring
  gives the pruning bound, and the search is seeded with greedy cliques
  grown from the highest-degree vertices. If the seed already meets the
  root colouring bound, the search is skipped entirely.

## How to run

The program reads the single `*.in` file in `/input` and writes one
integer per graph to `/output/<same-stem>.out`:

```sh
python3 -P -s main.py
```

Input format: line 1 is `T`; each graph starts with `N M` followed by
`M` lines `u v`. For local testing, `INPUT_DIR` / `OUTPUT_DIR`
environment variables can point at other directories.

## License

MIT — see [LICENSE](LICENSE).

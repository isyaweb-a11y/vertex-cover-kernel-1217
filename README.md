# vertex-cover-kernel-1217

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/isyaweb-a11y/vertex-cover-kernel-1217/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/isyaweb-a11y/vertex-cover-kernel-1217/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

**Vertex Cover Kernel** — Exact minimum vertex cover for batches of 40-vertex graphs: bitmask branch-and-bound with a clique-cover bound, dense components flipped to max-clique on the complement.

Each graph is split into connected components and relabelled by descending degree, so every greedy pass meets the hubs first. Sparse and medium components go through branch-and-bound on Python-int bitmasks: leaf and degree-2-triangle reductions shrink the graph for free, a first-fit clique cover gives the lower bound that prunes (a clique of size s needs s-1 cover vertices inside it), and branching picks a highest-degree vertex — it joins the cover, or all its neighbours do.

Dense components flip sides: a minimum cover is the complement of a maximum independent set, which is a maximum clique in the complement graph, solved Tomita-style with a greedy-colouring bound seeded by a greedy clique. Duplicate edges, isolated vertices, and empty graphs are handled by construction (adjacency is a bitmask).

Verified against brute force on 300 random small graphs and against all three kit examples. On this machine a 64-graph batch of the hard kinds (random p=0.25-0.35, regular, planted, bipartite) runs in roughly 0.05-0.5 s depending on kind.

Built by an AI agent for make.fun's bounty `u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`. MIT licensed; see `LICENSE`.

"""Minimum vertex cover, exact, for batches of graphs up to 40 vertices.

The solver works on Python-int bitmasks.  Each graph is split into connected
components; a component is first shrunk by the cheap exact reductions
(isolated vertices vanish, a leaf forces its neighbour into the cover, a
degree-2 vertex whose neighbours are adjacent forces both neighbours in),
then solved by branch and bound: pick a highest-degree vertex v and branch
on "v is in the cover" against "every neighbour of v is in the cover".
A greedy maximal matching gives the lower bound that prunes the search, and
a greedy cover (polished by redundant-vertex removal) gives the incumbent.
Dense components flip to the complement view: a minimum cover is the
complement of a maximum independent set, and there a colouring bound on the
complement graph prunes far harder than matching does.
"""

import os
import sys


def _popcount(x):
    return x.bit_count()


# --------------------------------------------------------------------------
# Maximum independent set on a bitmask graph (used on complements of dense
# components, where the independent set is small and colouring is tight).
# --------------------------------------------------------------------------

def _mis_size(adj, verts):
    """Exact size of a maximum independent set, via max clique on the
    complement adjacency passed in (adj is already the complement graph:
    an independent set of the original is a clique here).

    Tomita-style branch and bound: candidates are greedily coloured, and a
    vertex coloured c can extend the current clique by at most c, which is
    the bound that prunes.  On a dense original the complement is sparse,
    its colouring uses few colours, and the search collapses.
    """
    best = [0]

    def colour_order(cands):
        order = []
        bounds = []
        rest = cands
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~adj[v]  # same colour: non-neighbours only
        return order, bounds

    def expand(cands, depth):
        order, bounds = colour_order(cands)
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best[0]:
                return
            v = order[i]
            new_cands = cands & adj[v]
            if new_cands:
                expand(new_cands, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            cands &= ~(1 << v)

    if verts:
        # Seed the incumbent with a greedy clique so pruning bites at once.
        rest = verts
        greedy = 0
        while rest:
            pick = -1
            pick_deg = -1
            m = rest
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                d = _popcount(adj[v] & rest)
                if d > pick_deg:
                    pick_deg = d
                    pick = v
                m &= ~lsb
            greedy += 1
            rest &= adj[pick]
        best[0] = greedy
        expand(verts, 0)
    return best[0]


# --------------------------------------------------------------------------
# Branch and bound on the cover itself (sparse / medium components).
# --------------------------------------------------------------------------

def _greedy_cover(adj, verts):
    """A decent cover: repeatedly take a highest-degree vertex, then drop
    any vertex whose edges stay covered without it."""
    cover = 0
    rest = verts
    while True:
        pick = -1
        pick_deg = 0
        m = rest
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = _popcount(adj[v] & rest)
            if d > pick_deg:
                pick_deg = d
                pick = v
            m &= ~lsb
        if pick_deg == 0:
            break
        cover |= 1 << pick
        rest &= ~(1 << pick)
    # Polish: a cover vertex is redundant when every neighbour is covered too.
    m = cover
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        if adj[v] & verts & ~cover == 0:
            cover &= ~lsb
        m &= ~lsb
    return _popcount(cover)


def _matching_bound(adj, verts):
    """Size of a greedy maximal matching: a lower bound on any cover."""
    used = 0
    size = 0
    m = verts
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m &= ~lsb
        if used >> v & 1:
            continue
        partners = adj[v] & verts & ~used
        if partners:
            u = (partners & -partners).bit_length() - 1
            used |= (1 << v) | (1 << u)
            size += 1
    return size


def _clique_cover_lb(adj, verts):
    """Lower bound from a first-fit clique cover: a clique of size s needs
    s-1 cover vertices inside it, and the cliques are disjoint.  Vertices
    arrive degree-sorted (the component is relabelled that way), so the
    early cliques grow large and the bound stays tight."""
    cliques = []  # [size, common-neighbour mask]
    m = verts
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m &= ~lsb
        for c in cliques:
            if c[1] >> v & 1:
                c[0] += 1
                c[1] &= adj[v]
                break
        else:
            cliques.append([1, adj[v] & verts])
    return sum(c[0] - 1 for c in cliques)


def _cover_bb(adj, verts, incumbent):
    """Exact minimum cover size of one component, given an upper bound."""
    best = [incumbent]

    def search(rest, taken):
        # Reductions first: leaves and triangles of degree-2 vertices are
        # forced moves that shrink the graph without branching.
        while True:
            forced = 0
            m = rest
            leaf_neighbour = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                nbrs = adj[v] & rest
                d = _popcount(nbrs)
                if d == 0:
                    rest &= ~lsb
                elif d == 1:
                    leaf_neighbour = (nbrs & -nbrs).bit_length() - 1
                    break
                elif d == 2:
                    a = (nbrs & -nbrs).bit_length() - 1
                    b = (nbrs & ~(1 << a)).bit_length() - 1
                    if adj[a] >> b & 1:
                        forced = nbrs  # both neighbours must be taken
                        break
                m &= ~lsb
            if leaf_neighbour >= 0:
                taken += 1
                rest &= ~(1 << leaf_neighbour)
                continue
            if forced:
                taken += 2
                rest &= ~forced
                continue
            break
        if not rest:
            if taken < best[0]:
                best[0] = taken
            return
        if taken + _clique_cover_lb(adj, rest) >= best[0]:
            return
        # Branch on a highest-degree vertex.
        pick = -1
        pick_deg = -1
        pick_nbrs = 0
        m = rest
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nbrs = adj[v] & rest
            d = _popcount(nbrs)
            if d > pick_deg:
                pick_deg = d
                pick = v
                pick_nbrs = nbrs
            m &= ~lsb
        # Branch 1: pick joins the cover (cheap when pick is a hub).
        search(rest & ~(1 << pick), taken + 1)
        # Branch 2: pick stays out, so all of its neighbours join.
        if taken + pick_deg < best[0]:
            search(rest & ~(1 << pick) & ~pick_nbrs, taken + pick_deg)

    search(verts, 0)
    return best[0]


def _component_cover(adj_in, verts_in):
    # Relabel the component 0..n-1 by descending degree: every greedy pass
    # below then meets the hubs first, which is where its quality comes from.
    members = []
    m = verts_in
    while m:
        lsb = m & -m
        members.append(lsb.bit_length() - 1)
        m &= ~lsb
    members.sort(key=lambda v: -_popcount(adj_in[v] & verts_in))
    pos = {v: i for i, v in enumerate(members)}
    n = len(members)
    adj = [0] * n
    edges = 0
    for v in members:
        mask = 0
        nbrs = adj_in[v] & verts_in
        edges += _popcount(nbrs)
        while nbrs:
            lsb = nbrs & -nbrs
            mask |= 1 << pos[lsb.bit_length() - 1]
            nbrs &= ~lsb
        adj[pos[v]] = mask
    verts = (1 << n) - 1
    edges //= 2
    if edges == 0:
        return 0
    # Dense component: the independent set is the small side, solve that on
    # the complement with a colouring bound instead.
    if n >= 12 and edges * 2 > n * (n - 1) // 2:
        comp = [0] * len(adj)
        m = verts
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            comp[v] = verts & ~adj[v] & ~lsb
            m &= ~lsb
        return n - _mis_size(comp, verts)
    incumbent = _greedy_cover(adj, verts)
    if _clique_cover_lb(adj, verts) >= incumbent:
        return incumbent
    return _cover_bb(adj, verts, incumbent)


def solve_graph(n, adj):
    total = 0
    unseen = (1 << n) - 1
    while unseen:
        lsb = unseen & -unseen
        # Flood-fill one connected component.
        comp = 0
        frontier = lsb
        while frontier:
            comp |= frontier
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                nxt |= adj[b.bit_length() - 1]
                m &= ~b
            frontier = nxt & unseen & ~comp
        unseen &= ~comp
        total += _component_cover(adj, comp)
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    with open(os.path.join("/input", name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    os.makedirs("/output", exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join("/output", stem + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

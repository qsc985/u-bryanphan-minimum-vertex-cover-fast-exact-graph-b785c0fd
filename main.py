#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of graphs with N <= 40.

Reads the single ``*.in`` file in /input and writes one integer per graph
(the size of a minimum vertex cover) to /output/<same-stem>.out.

Method, per connected component:
  * isolated vertices never belong to a cover;
  * a bipartite component is solved exactly by Koenig's theorem
    (minimum cover size == maximum matching size);
  * otherwise the cover size is N - (maximum independent set size), and
    the maximum independent set is found as a maximum clique of the
    complement graph with a bitset branch-and-bound using greedy
    colouring bounds (Tomita-style BBMC), seeded by greedy cliques.

Pure standard library; adjacency is kept in Python int bitmasks.
"""

import os
import sys

sys.setrecursionlimit(10000)


def max_clique_size(comp_adj, verts):
    """Size of a maximum clique in the graph given by bitmask adjacency.

    comp_adj[i] is the neighbour mask of vertex i (global indices, no
    self-bit).  Only vertices in the mask ``verts`` are considered.
    """
    # Greedy clique seed: start from each of a few high-degree vertices.
    best = 0
    cand_all = verts
    deg_order = []
    m = verts
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        deg_order.append(((comp_adj[v] & verts).bit_count(), v))
        m ^= lsb
    deg_order.sort(reverse=True)
    for _, start in deg_order[:6]:
        size = 1
        cand = comp_adj[start] & verts
        while cand:
            # pick the candidate with most neighbours inside cand
            bv = -1
            bd = -1
            mm = cand
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                d = (comp_adj[v] & cand).bit_count()
                if d > bd:
                    bd = d
                    bv = v
                mm ^= lsb
            size += 1
            cand &= comp_adj[bv]
        if size > best:
            best = size
    if best == verts.bit_count():
        return best

    adj = comp_adj

    def colour_sort(cand):
        # Greedy colouring of cand: order[] with non-decreasing colours;
        # colours[i] bounds any clique inside order[:i+1].
        order = []
        colours = []
        colour = 0
        p = cand
        while p:
            colour += 1
            q = p
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order.append(v)
                colours.append(colour)
                p ^= lsb
                q ^= lsb
                q &= ~adj[v]
        return order, colours

    # Colour the root once: if the greedy seed already meets the colouring
    # bound it is optimal, and otherwise the root expansion reuses this
    # colouring instead of recomputing it.
    root_order, root_colours = colour_sort(cand_all)
    if root_colours[-1] <= best:
        return best

    def expand(cand, depth, precomputed=None):
        nonlocal best
        if precomputed is None:
            order, colours = colour_sort(cand)
        else:
            order, colours = precomputed
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new_cand = cand & adj[v]
            if new_cand:
                expand(new_cand, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(cand_all, 0, (root_order, root_colours))
    return best


def bipartite_cover_size(adj, comp):
    """Minimum vertex cover size of a bipartite component (Koenig).

    Returns None if the component is not bipartite.  ``comp`` is a list
    of vertices; adj holds neighbour bitmasks.
    """
    colour = {}
    left = []
    for s in comp:
        if s in colour:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if colour[v] == 0:
                left.append(v)
            nbrs = adj[v]
            while nbrs:
                lsb = nbrs & -nbrs
                u = lsb.bit_length() - 1
                nbrs ^= lsb
                c = colour.get(u)
                if c is None:
                    colour[u] = colour[v] ^ 1
                    stack.append(u)
                elif c == colour[v]:
                    return None
    # Maximum matching from the left side (Kuhn's algorithm; N <= 40).
    match_r = {}

    def augment(v, seen):
        nbrs = adj[v]
        while nbrs:
            lsb = nbrs & -nbrs
            u = lsb.bit_length() - 1
            nbrs ^= lsb
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in left:
        if augment(v, set()):
            matching += 1
    return matching


def cover_size(n, adj):
    """Exact minimum vertex cover size of one graph."""
    seen = [False] * n
    total = 0
    for s in range(n):
        if seen[s] or adj[s] == 0:
            seen[s] = True
            continue
        # collect the connected component of s
        comp = []
        stack = [s]
        seen[s] = True
        comp_mask = 0
        while stack:
            v = stack.pop()
            comp.append(v)
            comp_mask |= 1 << v
            nbrs = adj[v]
            while nbrs:
                lsb = nbrs & -nbrs
                u = lsb.bit_length() - 1
                nbrs ^= lsb
                if not seen[u]:
                    seen[u] = True
                    stack.append(u)
        if len(comp) == 1:
            continue
        bip = bipartite_cover_size(adj, comp)
        if bip is not None:
            total += bip
            continue
        # complement adjacency restricted to the component
        comp_adj = [0] * n
        for v in comp:
            comp_adj[v] = comp_mask & ~adj[v] & ~(1 << v)
        total += len(comp) - max_clique_size(comp_adj, comp_mask)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("INPUT_DIR", "/input")
    out_dir = os.environ.get("OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()

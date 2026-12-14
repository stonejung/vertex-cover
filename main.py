"""Minimum vertex cover size for a batch of graphs (N <= 40 each).

Reads the single .in file in MAKEFUN_INPUT_DIR (fallback /input) and
writes the matching .out file in MAKEFUN_OUTPUT_DIR (fallback /output),
one integer per graph.

Method: minimum vertex cover = N - maximum independent set.  Each graph
is split into connected components (bitset BFS that also 2-colours);
bipartite components are solved exactly by Koenig's theorem (maximum
matching), degree-0/1 vertices are stripped into the independent set,
and each remaining core is solved as a maximum clique problem on the
complement graph with a bitset branch-and-bound (BBMC-style greedy
colouring bound; vertices ordered by degree, or by complement degeneracy
for near-regular sparse cores).  Deterministic, standard library only.
"""

import os

BIT = [1 << i for i in range(40)]


def matching_size(adj, left, right):
    """Maximum bipartite matching; left/right are vertex bitmasks."""
    match_r = [-1] * 40
    seen = [0] * 40
    stamp = [0]

    def augment(u):
        nb = adj[u] & right
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen[v] == stamp[0]:
                continue
            seen[v] = stamp[0]
            if match_r[v] < 0 or augment(match_r[v]):
                match_r[v] = u
                return True
        return False

    # Greedy pre-matching, then augment the rest.
    size = 0
    unmatched = []
    q = left
    while q:
        b = q & -q
        u = b.bit_length() - 1
        q ^= b
        nb = adj[u] & right
        placed = False
        while nb:
            b2 = nb & -nb
            v = b2.bit_length() - 1
            nb ^= b2
            if match_r[v] < 0:
                match_r[v] = u
                size += 1
                placed = True
                break
        if not placed:
            unmatched.append(u)
    for u in unmatched:
        stamp[0] += 1
        if augment(u):
            size += 1
    return size


def degeneracy_order(adj, verts, degs):
    """Colouring order for a near-regular sparse core: the degeneracy order
    of the complement graph, computed on the original graph (repeatedly
    remove a maximum-degree vertex; reverse the removal order).  Bucket
    queue over degrees, so neighbour updates touch only original edges."""
    deg = [0] * 40
    buckets = [0] * 40
    top = 0
    for v, d in zip(verts, degs):
        deg[v] = d
        buckets[d] |= BIT[v]
        if d > top:
            top = d
    alive = 0
    for v in verts:
        alive |= BIT[v]
    removal = []
    for _ in verts:
        while not buckets[top]:
            top -= 1
        b = buckets[top] & -buckets[top]
        v = b.bit_length() - 1
        buckets[top] ^= b
        alive ^= b
        removal.append(v)
        nb = adj[v] & alive
        while nb:
            b2 = nb & -nb
            u = b2.bit_length() - 1
            nb ^= b2
            d = deg[u]
            buckets[d] ^= b2
            buckets[d - 1] |= b2
            deg[u] = d - 1
    removal.reverse()
    return removal


def max_clique_complement(adj, comp, verts, degs):
    """Alpha (max independent set size) of the induced subgraph on comp,
    as a maximum clique in its complement graph.  comp has min degree >= 2
    within itself and is not bipartite; verts/degs describe it."""
    lo = min(degs)
    hi = max(degs)
    if hi - lo <= 2 and hi <= 7 and len(verts) >= 24:
        verts = degeneracy_order(adj, verts, degs)
    elif lo == hi:
        # Regular core: keep original indices, no remapping cost.
        cadj = [0] * 40
        for v in verts:
            cadj[v] = comp & ~adj[v] & ~BIT[v]
        return _mcq(cadj, comp)
    else:
        order = sorted(range(len(verts)), key=degs.__getitem__)
        verts = [verts[i] for i in order]
    pos = [0] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    m = len(verts)
    full = (1 << m) - 1
    cadj = [0] * m
    for i, v in enumerate(verts):
        mask = 0
        nb = adj[v] & comp
        while nb:
            b = nb & -nb
            mask |= BIT[pos[b.bit_length() - 1]]
            nb ^= b
        cadj[i] = full & ~mask & ~BIT[i]
    return _mcq(cadj, full)


def _mcq(cadj, start):
    """Maximum clique size in the graph with adjacency bitmasks cadj,
    searching within the vertex mask start (BBMC branch-and-bound)."""
    # Greedy lower bound: repeatedly take a vertex of max degree.
    best = 0
    q = start
    while q:
        bv = -1
        bd = -1
        r = q
        while r:
            b = r & -r
            v = b.bit_length() - 1
            r ^= b
            d = (cadj[v] & q).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        q &= cadj[bv]

    closed = [c | BIT[v] for v, c in enumerate(cadj)]

    def expand(p, depth, cadj=cadj, closed=closed):
        nonlocal best
        # Greedy colouring of the complement: classes are cliques of the
        # original graph, so their number bounds the independent set size.
        classes = []
        uncolored = p
        while uncolored:
            cls = 0
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                cls |= b
                uncolored ^= b
                avail &= ~closed[v]
            classes.append(cls)
        k = len(classes)
        while k:
            if depth + k <= best:
                return
            cls = classes[k - 1]
            b = cls & -cls
            v = b.bit_length() - 1
            newp = p & cadj[v]
            if newp:
                expand(newp, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            p ^= b
            cls ^= b
            if cls:
                classes[k - 1] = cls
            else:
                k -= 1

    expand(start, 0)
    return best


def alpha(adj, mask):
    """Maximum independent set size of the induced subgraph on mask."""
    total = 0
    rest = mask
    while rest:
        # Bitset BFS: one component, 2-coloured if bipartite.
        root = rest & -rest
        side0 = root
        side1 = 0
        frontier = root
        bipartite = True
        cur_side = 0
        while frontier:
            nxt = 0
            q = frontier
            while q:
                b = q & -q
                nxt |= adj[b.bit_length() - 1]
                q ^= b
            nxt &= rest
            if cur_side == 0:
                if nxt & side0:
                    bipartite = False
                new = nxt & ~side0 & ~side1
                side1 |= new
            else:
                if nxt & side1:
                    bipartite = False
                new = nxt & ~side0 & ~side1
                side0 |= new
            frontier = new
            cur_side ^= 1
        comp = side0 | side1
        rest &= ~comp
        size = comp.bit_count()
        if size == 1:
            total += 1
            continue
        if bipartite:
            if side0.bit_count() <= side1.bit_count():
                total += size - matching_size(adj, side0, side1)
            else:
                total += size - matching_size(adj, side1, side0)
            continue
        verts = []
        degs = []
        q = comp
        while q:
            b = q & -q
            v = b.bit_length() - 1
            q ^= b
            verts.append(v)
            degs.append((adj[v] & comp).bit_count())
        if min(degs) >= 2:
            total += max_clique_complement(adj, comp, verts, degs)
            continue
        # Strip degree-0/1 vertices: some maximum independent set contains
        # each such vertex (for degree 1, instead of its only neighbour).
        taken = 0
        core = comp
        changed = True
        while changed:
            changed = False
            q = core
            while q:
                b = q & -q
                v = b.bit_length() - 1
                q ^= b
                if not core & b:
                    continue
                nb = adj[v] & core
                d = nb.bit_count()
                if d == 0:
                    taken += 1
                    core ^= b
                    changed = True
                elif d == 1:
                    taken += 1
                    core &= ~nb
                    core ^= b
                    changed = True
        if not core:
            total += taken
        else:
            total += taken + alpha(adj, core)
    return total


def solve(adj, n):
    return n - alpha(adj, (1 << n) - 1)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    i = 1
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(solve(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()

"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles (T, then per puzzle: "N K", the grid,
then K inequalities "r1 c1 r2 c2" meaning cell1 < cell2) from the single
file in the input directory and writes the solved grids to the matching
file in the output directory.  With no input file present it falls back
to stdin/stdout for local checks.

Method: every cell keeps a bitmask of its still-possible values
(bit v-1 = value v).  A work queue propagates every shrinkage:

* a cell reduced to one value removes that value from its row and
  column peers (naked singles, cascading);
* an inequality a < b trims b to values above a's smallest remaining
  value and a to values below b's largest remaining value.  Because
  the queue re-fires whenever either side shrinks, bounds travel
  through chains of still-empty cells, not only past filled ones;
* once the queue drains, each row/column that changed since its last
  scan is checked for hidden singles (a value that fits in exactly
  one cell of the unit, found with a two-accumulator bit trick) and
  naked pairs (two cells holding the same two values claim them, so
  those values leave the unit's other cells).  Any cell forced or
  shrunk by a scan re-enters the queue.

Search branches on the open cell with the fewest remaining values
(ties broken by inequality degree), trying first the value that
appears in the most peer domains, and copies the small domain list
per branch.
"""

import os
import sys

# Popcount for every possible domain mask (values 1..8 -> 8 bits).
POP = [bin(i).count("1") for i in range(256)]

# Per-size geometry, built once and shared by every puzzle of that size:
#   peers[i]     tuple of the other cells in i's row and column
#   units        tuple of row tuples followed by column tuples
#   unit_mask[i] bitmask of the two units (row, column) holding cell i
_GEOMETRY = {}


def geometry(n):
    geo = _GEOMETRY.get(n)
    if geo is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        unit_mask = [(1 << (i // n)) | (1 << (n + i % n))
                     for i in range(n * n)]
        geo = (tuple(peers), tuple(units), tuple(unit_mask))
        _GEOMETRY[n] = geo
    return geo


def propagate(dom, stack, peers, units, unit_mask, greater, smaller):
    """Drain the work queue, mutating dom.  False on contradiction.

    greater[i]: cells that must exceed i; smaller[i]: cells below i.
    Only units whose cells shrank since their last scan are rescanned
    for hidden singles / naked pairs; `dirty` tracks them.
    """
    inqueue = bytearray(len(dom))
    dirty = 0
    for i in stack:
        inqueue[i] = 1
        dirty |= unit_mask[i]
    while True:
        while stack:
            i = stack.pop()
            inqueue[i] = 0
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:
                # Singleton: its value leaves the row and column.
                for p in peers[i]:
                    pd = dom[p]
                    if pd & d:
                        nd = pd ^ d
                        if nd == 0:
                            return False
                        dom[p] = nd
                        dirty |= unit_mask[p]
                        if not inqueue[p]:
                            inqueue[p] = 1
                            stack.append(p)
            gt = greater[i]
            if gt:
                # Partners must exceed i's smallest remaining value:
                # drop every bit at or below it.
                keep = ~((1 << (d & -d).bit_length()) - 1)
                for j in gt:
                    jd = dom[j]
                    nd = jd & keep
                    if nd != jd:
                        if nd == 0:
                            return False
                        dom[j] = nd
                        dirty |= unit_mask[j]
                        if not inqueue[j]:
                            inqueue[j] = 1
                            stack.append(j)
            lt = smaller[i]
            if lt:
                # Partners must stay below i's largest remaining value.
                keep = (1 << (d.bit_length() - 1)) - 1
                for j in lt:
                    jd = dom[j]
                    nd = jd & keep
                    if nd != jd:
                        if nd == 0:
                            return False
                        dom[j] = nd
                        dirty |= unit_mask[j]
                        if not inqueue[j]:
                            inqueue[j] = 1
                            stack.append(j)
        if not dirty:
            return True
        # Scan each changed unit once.  Hidden singles: values
        # occurring in exactly one cell force that cell; seen/dup
        # accumulate over the unit's domains, singles = seen & ~dup.
        # Naked pairs: two cells with the same two values claim them.
        forced = False
        scan = []
        while dirty:
            b = dirty & -dirty
            dirty ^= b
            scan.append(units[b.bit_length() - 1])
        for unit in scan:
            seen = 0
            dup = 0
            pair_domains = {}
            for i in unit:
                d = dom[i]
                dup |= seen & d
                seen |= d
                if POP[d] == 2:
                    pair_domains[d] = pair_domains.get(d, 0) + 1
            for pd, cnt in pair_domains.items():
                if cnt == 2:
                    for i in unit:
                        d = dom[i]
                        if d != pd and d & pd:
                            nd = d & ~pd
                            if nd == 0:
                                return False
                            dom[i] = nd
                            dirty |= unit_mask[i]
                            forced = True
                            if not inqueue[i]:
                                inqueue[i] = 1
                                stack.append(i)
            singles = seen & ~dup
            if singles:
                for i in unit:
                    hit = dom[i] & singles
                    if hit and hit != dom[i]:
                        if hit & (hit - 1):
                            # Two unit-unique values in one cell: the
                            # other one has nowhere to go.
                            return False
                        dom[i] = hit
                        dirty |= unit_mask[i]
                        forced = True
                        if not inqueue[i]:
                            inqueue[i] = 1
                            stack.append(i)
        if not forced:
            return True


def search(dom, peers, units, unit_mask, greater, smaller, degree):
    """dom is fully propagated.  Return a solved domain list or None."""
    # Branch on the open cell with fewest values; ties go to the cell
    # touched by the most inequalities.
    best = -1
    best_key = 99
    for i, d in enumerate(dom):
        c = POP[d]
        if 1 < c:
            key = c * 16 - degree[i]
            if key < best_key:
                best_key = key
                best = i
                if c == 2 and degree[i] >= 4:
                    break
    if best < 0:
        return dom
    # Try first the value appearing in the most peer domains: it is
    # the value the neighbourhood is most committed to, and measured
    # fastest on generated minimal-clue puzzles.
    m = dom[best]
    scored = []
    while m:
        bit = m & -m
        m ^= bit
        score = 0
        for p in peers[best]:
            if dom[p] & bit:
                score += 1
        scored.append((-score, bit))
    scored.sort()
    for _, bit in scored:
        child = dom[:]
        child[best] = bit
        if propagate(child, [best], peers, units, unit_mask,
                     greater, smaller):
            solved = search(child, peers, units, unit_mask,
                            greater, smaller, degree)
            if solved is not None:
                return solved
    return None


def solve_one(nums, pos):
    """Solve the puzzle starting at nums[pos]; return (grid, next_pos).

    grid is a flat list of N*N solved values.
    """
    n = nums[pos]
    k = nums[pos + 1]
    pos += 2
    cells = n * n
    full = (1 << n) - 1
    dom = [full] * cells
    stack = []
    for i in range(cells):
        v = nums[pos + i]
        if v:
            dom[i] = 1 << (v - 1)
            stack.append(i)
    pos += cells
    greater = [[] for _ in range(cells)]
    smaller = [[] for _ in range(cells)]
    degree = [0] * cells
    for _ in range(k):
        a = nums[pos] * n + nums[pos + 1]
        b = nums[pos + 2] * n + nums[pos + 3]
        pos += 4
        greater[a].append(b)
        smaller[b].append(a)
        degree[a] += 1
        degree[b] += 1
        stack.append(a)
        stack.append(b)
    peers, units, unit_mask = geometry(n)
    if not propagate(dom, stack, peers, units, unit_mask,
                     greater, smaller):
        raise ValueError("unsatisfiable puzzle")
    solved = search(dom, peers, units, unit_mask, greater, smaller, degree)
    if solved is None:
        raise ValueError("unsatisfiable puzzle")
    # Each domain is a singleton bit; its position is the value.
    return [d.bit_length() for d in solved], n, pos


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    lines = []
    append = lines.append
    for _ in range(t):
        grid, n, pos = solve_one(nums, pos)
        for r in range(n):
            append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        entries = sorted(os.listdir(in_dir))
    except OSError:
        entries = []
    for entry in entries:
        if entry.endswith(".in"):
            name = entry
            break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()

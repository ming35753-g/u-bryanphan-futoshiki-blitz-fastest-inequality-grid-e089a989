"""Local tests and benchmark for the Futoshiki solver.

Generates random puzzles (a random Latin square, a subset of its
neighbour inequalities and givens kept as clues), solves them with
main.solve_batch, and validates every grid against the rules.  Also
times a hard 8x8 batch and runs a plain backtracking baseline --
cells in reading order, values ascending, inequalities checked only
against already-filled cells -- under a node cap, to show what the
propagation in main.py buys.

Run: python3 test_bench.py
"""

import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import main as solver


def random_latin(n, rng):
    """A Latin square via the solver's own propagation + shuffled values."""
    dom = [(1 << n) - 1] * (n * n)
    peers, units, unit_mask = solver.geometry(n)
    empty = [[] for _ in range(n * n)]

    def rec(dom):
        best, best_count = -1, 99
        for i, d in enumerate(dom):
            c = solver.POP[d]
            if 1 < c < best_count:
                best_count, best = c, i
        if best < 0:
            return dom
        bits = []
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            bits.append(bit)
        rng.shuffle(bits)
        for bit in bits:
            child = dom[:]
            child[best] = bit
            if solver.propagate(child, [best], peers, units, unit_mask,
                                empty, empty):
                solved = rec(child)
                if solved is not None:
                    return solved
        return None

    return [d.bit_length() for d in rec(dom)]


def make_puzzle(n, rng, ineq_prob=0.6, given_prob=0.3):
    sol = random_latin(n, rng)
    ineqs = []
    for r in range(n):
        for c in range(n):
            i = r * n + c
            for j in (i + 1 if c + 1 < n else None,
                      i + n if r + 1 < n else None):
                if j is not None and rng.random() < ineq_prob:
                    ineqs.append((i, j) if sol[i] < sol[j] else (j, i))
    givens = [sol[i] if rng.random() < given_prob else 0
              for i in range(n * n)]
    return givens, ineqs


def encode(puzzles):
    lines = [str(len(puzzles))]
    for n, givens, ineqs in puzzles:
        lines.append(f"{n} {len(ineqs)}")
        for r in range(n):
            lines.append(" ".join(map(str, givens[r * n:(r + 1) * n])))
        for a, b in ineqs:
            lines.append(f"{a // n} {a % n} {b // n} {b % n}")
    return ("\n".join(lines) + "\n").encode()


def validate(puzzles, output):
    nums = list(map(int, output.split()))
    pos = 0
    for n, givens, ineqs in puzzles:
        grid = nums[pos:pos + n * n]
        pos += n * n
        assert len(grid) == n * n, "short output"
        want = set(range(1, n + 1))
        for r in range(n):
            assert set(grid[r * n:(r + 1) * n]) == want, "row not a perm"
        for c in range(n):
            assert {grid[r * n + c] for r in range(n)} == want, \
                "column not a perm"
        for i, v in enumerate(givens):
            assert v == 0 or grid[i] == v, "given not kept"
        for a, b in ineqs:
            assert grid[a] < grid[b], "inequality violated"
    assert pos == len(nums), "extra numbers in output"


def plain_backtrack(n, givens, ineqs, node_cap=300000):
    """Baseline: reading order, values ascending, inequalities only
    checked against filled cells.  Returns node count, or None if the
    cap was hit."""
    grid = givens[:]
    neighbours = [[] for _ in range(n * n)]
    for a, b in ineqs:
        neighbours[a].append((b, True))   # grid[a] < grid[b]
        neighbours[b].append((a, False))
    nodes = [0]

    def ok(i, v):
        r, c = divmod(i, n)
        for cc in range(n):
            if grid[r * n + cc] == v:
                return False
        for rr in range(n):
            if grid[rr * n + c] == v:
                return False
        for j, i_is_smaller in neighbours[i]:
            if grid[j]:
                if i_is_smaller and not v < grid[j]:
                    return False
                if not i_is_smaller and not grid[j] < v:
                    return False
        return True

    def rec(i):
        if nodes[0] > node_cap:
            return False
        if i == n * n:
            return True
        if grid[i]:
            return rec(i + 1)
        for v in range(1, n + 1):
            nodes[0] += 1
            if ok(i, v):
                grid[i] = v
                if rec(i + 1):
                    return True
                grid[i] = 0
        return False

    return nodes[0] if rec(0) else None


def main():
    rng = random.Random(20261218)

    # Correctness across every size, including edge shapes: no
    # inequalities, no givens, inequality-dense.
    puzzles = []
    for n in range(4, 9):
        for ineq_prob, given_prob in ((0.6, 0.3), (0.0, 0.4),
                                      (0.95, 0.05), (0.6, 0.0)):
            givens, ineqs = make_puzzle(n, rng, ineq_prob, given_prob)
            puzzles.append((n, givens, ineqs))
    validate(puzzles, solver.solve_batch(encode(puzzles)))
    print(f"correctness: {len(puzzles)} puzzles (sizes 4..8) valid")

    # Hard batch timing: 20 sparse 8x8 puzzles, many inequalities.
    hard = []
    for _ in range(20):
        givens, ineqs = make_puzzle(8, rng, ineq_prob=0.9,
                                    given_prob=0.12)
        hard.append((8, givens, ineqs))
    data = encode(hard)
    validate(hard, solver.solve_batch(data))
    reps = 20
    t0 = time.process_time()
    for _ in range(reps):
        solver.solve_batch(data)
    per_batch = (time.process_time() - t0) / reps * 1000
    print(f"hard batch: 20x 8x8 in {per_batch:.1f} ms CPU "
          f"({per_batch / 20:.2f} ms/puzzle, cap is 1900 ms/batch)")

    # Baseline comparison on the same hard puzzles.
    capped = 0
    t0 = time.process_time()
    for n, givens, ineqs in hard:
        if plain_backtrack(n, givens, ineqs) is None:
            capped += 1
    print(f"plain backtracker: hit the 300k-node cap on {capped}/20 "
          f"hard puzzles ({time.process_time() - t0:.1f} s CPU spent)")
    print("all checks passed")


if __name__ == "__main__":
    main()

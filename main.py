"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles from /input/<id>.in (or
$MAKEFUN_INPUT_DIR) and writes the solved grids to /output/<id>.out
(or $MAKEFUN_OUTPUT_DIR).  Run by hand with no input file present, it
reads the batch from standard input and writes to standard output.

Method: every cell keeps a bitmask of its possible values.  A work
queue propagates three deductions to a fixed point -- a cell with one
value left removes it from its row and column; an inequality a < b
trims a below b's largest value and b above a's smallest, carrying
bounds through empty cells; and each row/column is scanned (only the
units a change touched) for hidden singles and naked pairs.  Search
branches on the open cell with the fewest values left (MRV), copying
the masks.  Values are tried least-constraining first, except on
sparse large grids where most-constraining first measured faster.
"""

import os
import sys

POP = [bin(i).count("1") for i in range(256)]
_PEERS = {}
_UNITS = {}


def _peers_units(n):
    got = _PEERS.get(n)
    if got is not None:
        return got, _UNITS[n]
    peers = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    _PEERS[n] = peers
    _UNITS[n] = units
    return peers, units


def solve(n, givens, ineq):
    """givens: flat list of n*n ints (0 = empty).
    ineq: list of (a, b) flat indices meaning grid[a] < grid[b].
    Returns the solved flat list of values."""
    peers, units = _peers_units(n)
    cells = n * n
    full = (1 << n) - 1
    less = [[] for _ in range(cells)]     # less[i]: cells j with i < j
    greater = [[] for _ in range(cells)]  # greater[i]: cells j with j < i
    for a, b in ineq:
        less[a].append(b)
        greater[b].append(a)
    less = [tuple(x) for x in less]
    greater = [tuple(x) for x in greater]
    unit_of = [(i // n, n + i % n) for i in range(cells)]
    dom0 = [full] * cells
    ngiven = 0
    for i, v in enumerate(givens):
        if v:
            dom0[i] = 1 << (v - 1)
            ngiven += 1
    # Sparse large grids branch better most-constraining first;
    # everything else least-constraining first (measured on
    # minimal-clue generated puzzles and the public examples).
    most_first = n >= 7 and ngiven <= 6
    pop = POP
    inq = bytearray(cells)

    def propagate(dom, stack, changed):
        for i in stack:
            inq[i] = 1
        while stack:
            i = stack.pop()
            inq[i] = 0
            di = dom[i]
            if di == 0:
                for x in stack:
                    inq[x] = 0
                return False
            if di & (di - 1) == 0:
                for p in peers[i]:
                    dp = dom[p]
                    if dp & di:
                        dp &= ~di
                        if dp == 0:
                            for x in stack:
                                inq[x] = 0
                            return False
                        dom[p] = dp
                        changed.append(p)
                        if not inq[p]:
                            inq[p] = 1
                            stack.append(p)
            lj = less[i]
            if lj:
                # i < j  =>  j > smallest value i can take
                keep = full ^ ((1 << (di & -di).bit_length()) - 1)
                for j in lj:
                    dj = dom[j]
                    nd = dj & keep
                    if nd != dj:
                        if nd == 0:
                            for x in stack:
                                inq[x] = 0
                            return False
                        dom[j] = nd
                        changed.append(j)
                        if not inq[j]:
                            inq[j] = 1
                            stack.append(j)
            gj = greater[i]
            if gj:
                # j < i  =>  j < largest value i can take
                keep = (1 << (di.bit_length() - 1)) - 1
                for j in gj:
                    dj = dom[j]
                    nd = dj & keep
                    if nd != dj:
                        if nd == 0:
                            for x in stack:
                                inq[x] = 0
                            return False
                        dom[j] = nd
                        changed.append(j)
                        if not inq[j]:
                            inq[j] = 1
                            stack.append(j)
        return True

    def scan_unit(dom, unit, changed):
        # Hidden singles: a value that fits in only one cell of the
        # unit must go there.  once/twice are bit tricks over the
        # cells' masks: values seen in exactly one cell.
        once = 0
        twice = 0
        for i in unit:
            m = dom[i]
            twice |= once & m
            once |= m
        if once != full:
            return False
        singles = once & ~twice
        if singles:
            for i in unit:
                m = dom[i]
                s = m & singles
                if s and s != m:
                    if s & (s - 1):
                        return False
                    dom[i] = s
                    changed.append(i)
        # Naked pairs: two cells holding the same two values between
        # them take those values out of the rest of the unit.
        seen = []
        pairs = []
        for i in unit:
            m = dom[i]
            if pop[m] == 2:
                if m in seen:
                    if m in pairs:
                        return False
                    pairs.append(m)
                else:
                    seen.append(m)
        for m in pairs:
            for i in unit:
                d = dom[i]
                if d != m and d & m:
                    nd = d & ~m
                    if nd == 0:
                        return False
                    dom[i] = nd
                    changed.append(i)
        return True

    unit_mark = bytearray(2 * n)

    def fixpoint(dom, stack, init_units):
        # Dirty units as a list plus a mark array (cleared as units
        # are scanned): cheaper than a set at every search node.
        # fixpoint is never re-entered while it runs, so the shared
        # mark array is safe; it is all-zero again on every exit.
        dirty = []
        for u in init_units:
            if not unit_mark[u]:
                unit_mark[u] = 1
                dirty.append(u)
        while True:
            changed = []
            if not propagate(dom, stack, changed):
                for u in dirty:
                    unit_mark[u] = 0
                return False
            for i in changed:
                u1, u2 = unit_of[i]
                if not unit_mark[u1]:
                    unit_mark[u1] = 1
                    dirty.append(u1)
                if not unit_mark[u2]:
                    unit_mark[u2] = 1
                    dirty.append(u2)
            to_scan = dirty
            dirty = []
            for u in to_scan:
                unit_mark[u] = 0
            changed2 = []
            for u in to_scan:
                if not scan_unit(dom, units[u], changed2):
                    return False
            if not changed2:
                return True
            stack = changed2
            for i in changed2:
                u1, u2 = unit_of[i]
                if not unit_mark[u1]:
                    unit_mark[u1] = 1
                    dirty.append(u1)
                if not unit_mark[u2]:
                    unit_mark[u2] = 1
                    dirty.append(u2)

    def search(dom, stack, init_units):
        if not fixpoint(dom, stack, init_units):
            return None
        best = -1
        bestc = 99
        for i, m in enumerate(dom):
            c = pop[m]
            if 1 < c < bestc:
                best = i
                bestc = c
                if c == 2:
                    break
        if best < 0:
            return dom
        m = dom[best]
        vals = []
        while m:
            b = m & -m
            vals.append(b)
            m ^= b
        if len(vals) > 1:
            scored = []
            for b in vals:
                s = 0
                for p in peers[best]:
                    if dom[p] & b:
                        s += 1
                scored.append((s, b))
            scored.sort(reverse=most_first)
            vals = [b for _, b in scored]
        u1, u2 = unit_of[best]
        for b in vals:
            nd = dom[:]
            nd[best] = b
            r = search(nd, [best], (u1, u2))
            if r is not None:
                return r
        return None

    dom = search(dom0, list(range(cells)), range(2 * n))
    return [m.bit_length() for m in dom]


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineq)
        for r in range(n):
            out_lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            text = solve_batch(data)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(text)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()

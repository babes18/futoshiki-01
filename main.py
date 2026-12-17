import os, sys
sys.setrecursionlimit(10000)

# Precomputed bit helpers for values 1..8 (bit v-1 = value v)
LT = [0]*10   # LT[x] = bits of values < x
GT = [0]*10   # GT[x] = bits of values > x
for _x in range(10):
    LT[_x] = (1 << (_x-1)) - 1 if _x > 1 else 0
    GT[_x] = (~((1 << _x) - 1)) & 0xFF


_LAYOUT = {}
def _layout(n):
    got = _LAYOUT.get(n)
    if got is None:
        peers = []
        for i in range(n*n):
            r, c = divmod(i, n)
            peers.append([r*n+j for j in range(n) if j != c] +
                         [j*n+c for j in range(n) if j != r])
        units = [[r*n+j for j in range(n)] for r in range(n)] + \
                [[j*n+c for j in range(n)] for c in range(n)]
        got = (peers, units)
        _LAYOUT[n] = got
    return got


def solve(n, grid, edges):
    nn = n * n
    full = (1 << n) - 1
    # inequality adjacency
    less = [[] for _ in range(nn)]   # less[a]: cells that must be > a
    more = [[] for _ in range(nn)]   # more[b]: cells that must be < b
    for a, b in edges:
        less[a].append(b)
        more[b].append(a)
    # longest-chain bounds: lo = 1 + longest chain below, hi = n - longest above
    lo = [1]*nn
    hi = [n]*nn
    # topo via repeated relaxation (nn<=64, edges sparse)
    for _ in range(n):
        changed = False
        for a, b in edges:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1; changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1; changed = True
        if not changed:
            break
    row_used = [0]*n
    col_used = [0]*n
    for i, v in enumerate(grid):
        if v:
            row_used[i//n] |= 1 << (v-1)
            col_used[i % n] |= 1 << (v-1)
    cand = [0]*nn
    for i in range(nn):
        v = grid[i]
        if v:
            cand[i] = 1 << (v-1)
        else:
            m = full & ~row_used[i//n] & ~col_used[i % n]
            m &= GT[lo[i]-1] & LT[hi[i]+1]
            cand[i] = m
    peers, units = _layout(n)

    def propagate(cand, queue):
        # queue: cells whose mask just shrank
        inq = bytearray(nn)
        for i in queue:
            inq[i] = 1
        head = 0
        while head < len(queue):
            i = queue[head]; head += 1; inq[i] = 0
            mi = cand[i]
            if mi == 0:
                return False
            if mi & (mi-1) == 0:
                # singleton: eliminate from peers
                for p in peers[i]:
                    if cand[p] & mi:
                        cand[p] &= ~mi
                        if cand[p] == 0:
                            return False
                        if not inq[p]:
                            queue.append(p); inq[p] = 1
            # inequality bounds: i < b  =>  b > min(i), i < max(b)
            mn = (mi & -mi).bit_length()  # min value
            mx = mi.bit_length()          # max value
            for b in less[i]:
                nm = cand[b] & GT[mn]
                if nm != cand[b]:
                    if nm == 0:
                        return False
                    cand[b] = nm
                    if not inq[b]:
                        queue.append(b); inq[b] = 1
            for a in more[i]:
                nm = cand[a] & LT[mx]
                if nm != cand[a]:
                    if nm == 0:
                        return False
                    cand[a] = nm
                    if not inq[a]:
                        queue.append(a); inq[a] = 1
        # hidden singles: a value with one home in a row/column is forced
        while True:
            forced = None
            for unit in units:
                seen = 0
                twice = 0
                for i in unit:
                    m = cand[i]
                    twice |= seen & m
                    seen |= m
                if seen != full:
                    return False
                single = seen & ~twice
                while single:
                    bit = single & -single; single ^= bit
                    for i in unit:
                        if cand[i] & bit:
                            if cand[i] != bit:
                                forced = (i, bit)
                            break
                    if forced:
                        break
                if forced:
                    break
            if not forced:
                return True
            i, bit = forced
            cand[i] = bit
            if not propagate(cand, [i]):
                return False

    seed = [i for i in range(nn)
            if less[i] or more[i] or cand[i] & (cand[i]-1) == 0]
    if not propagate(cand, seed):
        return grid

    def search(cand):
        # MRV
        best = -1; bestc = 99; bestm = 0
        for i in range(nn):
            m = cand[i]
            c = m.bit_count()
            if 1 < c < bestc:
                bestc = c; best = i; bestm = m
                if c == 2:
                    break
        if best < 0:
            return cand
        m = bestm
        while m:
            bit = m & -m; m ^= bit
            nc = cand[:]
            nc[best] = bit
            if propagate(nc, [best]):
                r = search(nc)
                if r is not None:
                    return r
        return None

    sol = search(cand)
    return [sol[i].bit_length() for i in range(nn)]


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    data = None
    out_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), 'rb') as f:
            data = f.read()
        base = name[:-3] if name.endswith('.in') else name
        out_path = os.path.join(out_dir, base + '.out')
    else:
        data = sys.stdin.buffer.read()
    it = iter(map(int, data.split()))
    t = next(it, 0)
    out = []
    for _ in range(t):
        n = next(it); k = next(it)
        grid = [next(it) for _ in range(n*n)]
        edges = []
        for _ in range(k):
            r1 = next(it); c1 = next(it); r2 = next(it); c2 = next(it)
            edges.append((r1*n+c1, r2*n+c2))
        sol = solve(n, grid, edges)
        for r in range(n):
            out.append(' '.join(map(str, sol[r*n:(r+1)*n])))
    text = '\n'.join(out) + ('\n' if out else '')
    if out_path:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, 'w') as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()

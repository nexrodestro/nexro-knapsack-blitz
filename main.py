import os
import sys
from _bisect import bisect_right
from itertools import accumulate, repeat

try:
    from _json import make_scanner

    class _Ctx:
        object_hook = None
        object_pairs_hook = None
        parse_float = float
        parse_int = int
        parse_constant = None
        strict = True
        memo = {}

    _scan = make_scanner(_Ctx())
    _trans = bytes.maketrans(b" \n\t\r", b",,,,")

    def parse(data):
        return _scan((b"[" + data.translate(_trans).rstrip(b",") + b"]").decode(), 0)[0]

except Exception:
    def parse(data):
        return list(map(int, data.split()))


_cache = {}


def swar_cap(ws, vs, W, ub=None):
    """Exact DP over capacities, fields of a big int packed SWAR-style.

    dp field c holds the best value using total weight at most c.
    ub, when given, is an upper bound on the optimum and only shrinks
    the field width.
    """
    tot = sum(vs)
    if ub is not None:
        lim = ub + max(vs)
        if lim < tot:
            tot = lim
    B = tot.bit_length() + 1
    if B < 2:
        B = 2
    key = (W, B)
    prm = _cache.get(key)
    if prm is None:
        ones = ((1 << (B * (W + 1))) - 1) // ((1 << B) - 1)
        prm = (ones, ones << (B - 1), (1 << (B * (W + 1))) - 1, B - 1, (1 << B) - 1)
        if len(_cache) < 512:
            _cache[key] = prm
    ones, G, full, g, fm = prm
    dp = 0
    for w, v in zip(ws, vs):
        if w > W or v == 0:
            continue
        cand = ((dp + v * ones) << (w * B)) & full
        d = (dp | G) - cand
        m = d & G
        mask = (m - (m >> g)) | m
        dp = cand ^ ((dp ^ cand) & mask)
    return (dp >> (W * B)) & fm


def swar_value(ws, vs, W):
    """Exact DP over values: field t holds the min weight reaching value t,
    capped at the sentinel W + 1."""
    V = sum(vs)
    B = (W + 1 + max(ws)).bit_length() + 1
    ones = ((1 << (B * (V + 1))) - 1) // ((1 << B) - 1)
    G = ones << (B - 1)
    full = (1 << (B * (V + 1))) - 1
    g = B - 1
    dp = ((W + 1) * ones) & ~((1 << B) - 1)
    low_inf = {}
    for w, v in zip(ws, vs):
        if v == 0:
            continue
        li = low_inf.get(v)
        if li is None:
            li = ((1 << (v * B)) - 1) // ((1 << B) - 1) * (W + 1)
            low_inf[v] = li
        cand = (((dp + w * ones) << (v * B)) & full) | li
        d = (cand | G) - dp
        m = d & G
        mask = (m - (m >> g)) | m
        dp = cand ^ ((dp ^ cand) & mask)
    m = (((W * ones) | G) - dp) & G
    if not m:
        return 0
    return (m.bit_length() - B) // B


def bb(items, W, budget, init_best=0):
    """Branch and bound over density-sorted items with the fractional
    knapsack bound. Returns the optimum above init_best, or None when
    the node budget runs out."""
    n = len(items)
    sw = [p[0] for p in items]
    sv = [p[1] for p in items]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + sw[i]
        pv[i + 1] = pv[i] + sv[i]
    best = init_best
    cap = W
    val = 0
    for i in range(n):
        if sw[i] <= cap:
            cap -= sw[i]
            val += sv[i]
    if val > best:
        best = val
    nodes = 0
    stack = [(0, W, 0)]
    while stack:
        i, cap, val = stack.pop()
        nodes += 1
        if nodes > budget:
            return None
        if val > best:
            best = val
        if i >= n:
            continue
        j = bisect_right(pw, pw[i] + cap, i, n + 1) - 1
        bound = val + (pv[j] - pv[i])
        if j < n:
            rem = cap - (pw[j] - pw[i])
            if rem:
                bound += sv[j] * rem / sw[j]
        if bound < best + 1 - 0.05:
            continue
        stack.append((i + 1, cap, val))
        if sw[i] <= cap:
            stack.append((i + 1, cap - sw[i], val + sv[i]))
    return best


def mitm(items, W):
    """Meet in the middle: subset sums packed as (weight << 64) | value
    ints, Horowitz-Sahni merge with prefix maxima and mapped bisects."""
    n = len(items)
    h = n // 2
    A = [0]
    for w, v in items[:h]:
        d = (w << 64) | v
        A += [x + d for x in A]
    A.sort()
    Aw = [x >> 64 for x in A]
    Ap = [0] + list(accumulate([x & 0xFFFFFFFFFFFFFFFF for x in A], max))
    B = [0]
    for w, v in items[h:]:
        d = (w << 64) | v
        B += [x + d for x in B]
    limits = []
    Bv = []
    for x in B:
        w = x >> 64
        if w <= W:
            limits.append(W - w)
            Bv.append(x & 0xFFFFFFFFFFFFFFFF)
    idx = map(bisect_right, repeat(Aw), limits)
    return max(map(int.__add__, Bv, map(Ap.__getitem__, idx)))


def core_solve(ws, vs, W):
    """Density sort, greedy lower bound, exact reduced-cost fixing around
    the fractional break item, then solve the remaining core exactly."""
    items = sorted(zip(ws, vs), key=lambda p: p[1] / p[0], reverse=True)
    n = len(items)
    # Float density order can swap near-equal densities; verify exactly.
    for i in range(n - 1):
        if items[i][1] * items[i + 1][0] < items[i + 1][1] * items[i][0]:
            from fractions import Fraction

            items.sort(key=lambda p: Fraction(p[1], p[0]), reverse=True)
            break
    sw = [p[0] for p in items]
    sv = [p[1] for p in items]
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + sw[i]
        pv[i + 1] = pv[i] + sv[i]
    cap = W
    best = 0
    for i in range(n):
        if sw[i] <= cap:
            cap -= sw[i]
            best += sv[i]
    for i in range(n):
        if sv[i] > best:
            best = sv[i]
    b = bisect_right(pw, W) - 1
    if b >= n:
        return pv[n]
    rem = W - pw[b]
    wb = sw[b]
    vb = sv[b]
    # gap * wb, exact: (fractional UB - best) * wb
    Gw = (pv[b] - best) * wb + vb * rem
    if Gw < wb:
        return best
    core = []
    base = 0
    capW = W
    for i in range(n):
        if i == b:
            core.append(items[i])
            continue
        rc = sv[i] * wb - vb * sw[i]
        if i < b:
            if rc >= Gw:
                base += sv[i]
                capW -= sw[i]
            else:
                core.append(items[i])
        elif -rc < Gw:
            core.append(items[i])
    if not core:
        return best if best > base else base
    init = best - base
    if init < 0:
        init = 0
    nc = len(core)
    if nc <= 30:
        # Near-equal densities make the fractional bound weak; go
        # straight to meet in the middle for those cores.
        spread = (core[0][1] / core[0][0]) / (core[-1][1] / core[-1][0])
        budget = 0 if spread < 3 else 3500
    elif capW >= 2000:
        budget = 700
    else:
        budget = 2500
    r = bb(core, capW, budget, init)
    if r is not None:
        ans = base + r
        return ans if ans > best else best
    # Exact fallbacks, cheapest estimated first.
    cws = [p[0] for p in core]
    cvs = [p[1] for p in core]
    ub = (pv[b] * wb + vb * rem) // wb - base
    cap_cost = nc * (capW + 1) * (ub.bit_length() + 2) if capW <= 400000 else None
    tot_v = sum(cvs)
    val_cost = nc * (tot_v + 1) * ((capW + max(cws)).bit_length() + 2) if tot_v <= 400000 else None
    if nc <= 32 and (cap_cost is None or (1 << (nc // 2)) * 4000 < cap_cost) and (
        val_cost is None or (1 << (nc // 2)) * 4000 < val_cost
    ):
        r = mitm(core, capW)
    elif cap_cost is not None and (val_cost is None or cap_cost <= val_cost):
        r = swar_cap(cws, cvs, capW, ub)
    elif val_cost is not None:
        r = swar_value(cws, cvs, capW)
    elif nc <= 34:
        r = mitm(core, capW)
    else:
        r = bb(core, capW, 1 << 62, init)
    ans = base + r
    return ans if ans > best else best


def solve_case(ws, vs, W):
    n = len(ws)
    if n == 0 or W == 0:
        return 0
    if sum(ws) <= W:
        return sum(vs)
    if W <= 90 and n <= 16:
        return swar_cap(ws, vs, W)
    if W <= 90 and n > 400:
        # Keep only the top W//w values of each weight w: a feasible set
        # never uses more items of that weight.
        groups = [[] for _ in range(W + 1)]
        apps = [g.append for g in groups]
        for w, v in zip(ws, vs):
            if v and w <= W:
                apps[w](v)
        tw = []
        tv = []
        for w in range(1, W + 1):
            g = groups[w]
            if not g:
                continue
            k = W // w
            if k >= len(g):
                top = g
            elif k <= 6:
                top = []
                for _ in range(k):
                    m = max(g)
                    top.append(m)
                    g.remove(m)
            else:
                g.sort(reverse=True)
                top = g[:k]
            for v in top:
                tw.append(w)
                tv.append(v)
        if sum(tw) <= W:
            return sum(tv)
        # Upper bound from the best density among kept items, exact.
        bw = tw[0]
        bv = tv[0]
        for w, v in zip(tw, tv):
            if v * bw > bv * w:
                bw = w
                bv = v
        return swar_cap(tw, tv, W, W * bv // bw + 1)
    if n > 2000:
        pairs = []
        app = pairs.append
        tw = 0
        tv = 0
        for w, v in zip(ws, vs):
            if v and w <= W:
                app((w, v))
                tw += w
                tv += v
        if tw <= W:
            return tv
    else:
        pairs = [(w, v) for w, v in zip(ws, vs) if v and w <= W]
        if not pairs:
            return 0
        if sum(p[0] for p in pairs) <= W:
            return sum(p[1] for p in pairs)
    if not pairs:
        return 0
    ws = [p[0] for p in pairs]
    vs = [p[1] for p in pairs]
    return core_solve(ws, vs, W)


def main():
    out_path = None
    data = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as f:
                data = f.read()
            out_path = "/output/" + name[:-3] + ".out"
            break
    if data is None:
        data = sys.stdin.buffer.read()
    nums = parse(data) if data.strip() else []
    if not nums:
        answers = []
    else:
        t = nums[0]
        answers = []
        p = 1
        for _ in range(t):
            n = nums[p]
            W = nums[p + 1]
            p += 2
            ws = nums[p : p + 2 * n : 2]
            vs = nums[p + 1 : p + 2 * n : 2]
            p += 2 * n
            answers.append(str(solve_case(ws, vs, W)))
    text = "\n".join(answers)
    if text:
        text += "\n"
    if out_path is not None:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()

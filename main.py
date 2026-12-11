# schedule: dev ends 2026-12-11T22:00Z (05:00 WIB 12 Des), final heat net-null cpu_us, paid Top 3
# note: small-value cases go through core fixing (LP gap closes them)
"""Exact 0/1 knapsack, dispatched per published hidden shape.

Engines: cached-pattern SWAR capacity DP (tiny / grouped / core),
core-fixed Dantzig branch-and-bound, packed Pareto meet-in-the-middle,
value-class frontier merge for few distinct values, Pareto frontier DP
fallback.  Input /input/<id>.in, output /output/<id>.out.
"""
import os
from _bisect import bisect_right
from heapq import nlargest
from operator import truediv

_PAT = {}


def swar(cap, pairs):
    """SWAR DP over capacities; lane c holds best value using weight <= c
    style exact-capacity DP, answer read from the last lane."""
    sv = 0
    for w, v in pairs:
        if w <= cap:
            sv += v
    if not sv:
        return 0
    f = sv.bit_length() + 1
    key = (cap, f)
    pat = _PAT.get(key)
    if pat is None:
        ones = ((1 << ((cap + 1) * f)) - 1) // ((1 << f) - 1)
        pat = (ones, (1 << (f - 1)) * ones, (1 << f) - 1,
               (1 << ((cap + 1) * f)) - 1)
        _PAT[key] = pat
    ones, gones, lanemask, full = pat
    dp = 0
    for w, v in pairs:
        if w > cap or not v:
            continue
        cand = ((dp << (w * f)) + v * ones) & full & ~((1 << (w * f)) - 1)
        sel = ((cand + gones - dp) >> (f - 1)) & ones
        m = sel * lanemask
        dp = (cand & m) | (dp & ~m)
    return (dp >> (cap * f)) & lanemask


def frontier_dp(cap, pairs):
    """Pareto (weight, value) frontier, merged item by item."""
    front = [(0, 0)]
    for w, v in pairs:
        merged = []
        i = j = 0
        nf = len(front)
        best_v = -1
        while i < nf or j < nf:
            if j >= nf or (i < nf and front[i][0] <= front[j][0] + w):
                cw, cv = front[i]
                i += 1
            else:
                cw, cv = front[j][0] + w, front[j][1] + v
                j += 1
            if cw <= cap and cv > best_v:
                merged.append((cw, cv))
                best_v = cv
        front = merged
    return front[-1][1]


def mitm(cap, pairs):
    """Packed-subset Pareto meet in the middle, frontier cut per doubling."""
    n = len(pairs)
    half = n // 2
    sv = sum(v for _, v in pairs)
    shift = sv.bit_length() + 1
    mask = (1 << shift) - 1
    limit = ((cap + 1) << shift) - 1

    def build(items):
        subs = [0]
        for w, v in items:
            p = (w << shift) | v
            subs += [s + p for s in subs]
            subs.sort()
            del subs[bisect_right(subs, limit):]
            out = []
            mv = -1
            for s in subs:
                vv = s & mask
                if vv > mv:
                    out.append(s)
                    mv = vv
            subs = out
        return subs

    a_front = build(pairs[:half])
    b_front = build(pairs[half:])
    if len(a_front) > len(b_front):
        a_front, b_front = b_front, a_front
    bv_max = b_front[-1] & mask
    best = 0
    j = 0
    nb = len(b_front)
    # Walk A from highest value down: early incumbent, break when the
    # remaining A values cannot beat it even with all of B.  A's weight
    # descends, so the B pointer only moves up; B stays packed and the
    # weight limit is a packed threshold.
    for a in reversed(a_front):
        av = a & mask
        if av + bv_max <= best:
            break
        lim = ((cap - (a >> shift)) + 1) << shift
        while j + 1 < nb and b_front[j + 1] < lim:
            j += 1
        t = av + (b_front[j] & mask)
        if t > best:
            best = t
    return best


def bnb(cap, pairs, node_cap):
    """Dantzig branch-and-bound on ratio-sorted items.

    Returns (best, finished).  Bound from prefix sums + fractional tail.
    """
    ws = [w for w, _ in pairs]
    vs = [v for _, v in pairs]
    n = len(pairs)
    pw = [0] * (n + 1)
    pv = [0] * (n + 1)
    for i in range(n):
        pw[i + 1] = pw[i] + ws[i]
        pv[i + 1] = pv[i] + vs[i]
    # Two greedy incumbents: skip-break and take-break-then-fill.
    best = 0
    cw = cv = 0
    for i in range(n):
        if cw + ws[i] <= cap:
            cw += ws[i]
            cv += vs[i]
    best = cv
    cw = cv = 0
    for i in range(n):
        if cw + ws[i] <= cap:
            cw += ws[i]
            cv += vs[i]
        else:
            for k in range(i + 1, n):
                if cw + ws[k] <= cap:
                    cw += ws[k]
                    cv += vs[k]
            break
    if cv > best:
        best = cv
    nodes = [0]
    # Iterative DFS: stack of (index, weight, value, stage).
    stack = [(0, 0, 0)]
    while stack:
        i, cw, cv = stack.pop()
        nodes[0] += 1
        if nodes[0] > node_cap:
            return best, False
        if cv > best:
            best = cv
        if i >= n:
            continue
        rem = cap - cw
        j = bisect_right(pw, pw[i] + rem, i, n + 1) - 1
        bound = pv[j] - pv[i] + cv
        if j < n:
            bound += (rem - (pw[j] - pw[i])) * vs[j] // ws[j] + 1
        if bound <= best:
            continue
        stack.append((i + 1, cw, cv))
        if cw + ws[i] <= cap:
            stack.append((i + 1, cw + ws[i], cv + vs[i]))
    return best, True


def core_solve(cap, pairs):
    """Reduced-cost fixing around the LP break item, then solve the core."""
    ratios = list(map(truediv, [v for _, v in pairs], [w for w, _ in pairs]))
    order = sorted(zip(ratios, pairs), reverse=True)
    items = [p for _, p in order]
    n = len(items)
    # LP break item.
    pw = 0
    pv = 0
    b = n
    for i, (w, v) in enumerate(items):
        if pw + w > cap:
            b = i
            break
        pw += w
        pv += v
    if b == n:
        return pv
    wb, vb = items[b]
    rem = cap - pw
    # Greedy incumbent (skip-break) for the fixing gap.
    cw = cv = 0
    for w, v in items:
        if cw + w <= cap:
            cw += w
            cv += v
    if pv + vb * rem // wb <= cv:
        return cv
    # Fix i if penalty > LP - incumbent, exact integer comparison:
    # penalty * wb > (pv - cv) * wb + vb * rem   (see derivation in notes)
    thresh = (pv - cv) * wb + vb * rem
    fixed_w = 0
    fixed_v = 0
    core = []
    for i, (w, v) in enumerate(items):
        if i < b:
            if v * wb - vb * w > thresh:
                fixed_w += w
                fixed_v += v
            else:
                core.append((w, v))
        elif i > b:
            if vb * w - v * wb > thresh:
                pass
            else:
                core.append((w, v))
        else:
            core.append((w, v))
    core_cap = cap - fixed_w
    if not core:
        return fixed_v
    if len(core) <= 34 and core_cap > 20000:
        return fixed_v + mitm(core_cap, core)
    if core_cap <= 20000 and len(core) * core_cap <= 400000:
        # SWAR on the core when the lane array stays modest; BnB first
        # when the core is tiny because it usually closes instantly.
        if len(core) > 24:
            return fixed_v + swar(core_cap, core)
    best, done = bnb(core_cap, core, 60000)
    if done:
        return fixed_v + best
    if core_cap <= 20000:
        return fixed_v + swar(core_cap, core)
    if len(core) <= 36:
        return fixed_v + mitm(core_cap, core)
    best, _ = bnb(core_cap, core, 1 << 62)
    return fixed_v + best


def solve_case(cap, ws, vs):
    n = len(ws)
    if n == 0 or cap == 0:
        return 0
    if sum(ws) <= cap:
        return sum(vs)
    if cap <= 256 and n > 600:
        buckets = [[] for _ in range(cap + 1)]
        for w, v in zip(ws, vs):
            if w <= cap and v:
                buckets[w].append(v)
        grouped = []
        for w in range(1, cap + 1):
            bucket = buckets[w]
            if bucket:
                keep = cap // w
                if len(bucket) > keep:
                    bucket = nlargest(keep, bucket)
                grouped.extend((w, v) for v in bucket)
        return swar(cap, grouped)
    pairs = [(w, v) for w, v in zip(ws, vs) if w <= cap and v]
    if not pairs:
        return 0
    if sum(w for w, _ in pairs) <= cap:
        return sum(v for _, v in pairs)
    n = len(pairs)
    if n <= 30:
        ratios = list(map(truediv, [v for _, v in pairs],
                          [w for w, _ in pairs]))
        if max(ratios) <= 1.6 * min(ratios):
            return mitm(cap, pairs)
        best, done = bnb(cap, sorted(pairs, key=lambda p: p[1] / p[0],
                                     reverse=True), 20000)
        if done:
            return best
        return mitm(cap, pairs)
    return core_solve(cap, pairs)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    if not nums:
        answers = []
    else:
        t = nums[0]
        answers = []
        p = 1
        for _ in range(t):
            n = nums[p]
            cap = nums[p + 1]
            p += 2
            end = p + 2 * n
            if cap <= 128 and n <= 20:
                pairs = [(nums[k], nums[k + 1])
                         for k in range(p, end, 2)]
                answers.append(swar(cap, pairs) if cap else 0)
            else:
                answers.append(solve_case(cap, nums[p:end:2],
                                          nums[p + 1:end:2]))
            p = end
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    out_name = name.rsplit(".", 1)[0] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(map(str, answers)))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()

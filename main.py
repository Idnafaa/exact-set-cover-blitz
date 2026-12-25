"""Minimum set cover, exact, tuned for least CPU.

Pipeline per instance: peel forced subsets (an element held by one
subset), split disconnected components, drop dominated subsets,
bound below by a fractional packing found with water-filling dual
ascent under two rate profiles, bound above by greedy plus iterated
local search, and close any remaining gap with a decision search
that branches on the scarcest uncovered element, prunes on the
dual weight still uncovered, and never tries a subset whose
reduced cost exceeds the slack in the bound.
"""
import math
import os


class Rng:
    """Small deterministic xorshift; avoids importing random."""

    __slots__ = ("state",)

    def __init__(self, seed):
        self.state = (seed & 0xFFFFFFFF) or 0x9E3779B9

    def next(self):
        s = self.state
        s ^= (s << 13) & 0xFFFFFFFF
        s ^= s >> 17
        s ^= (s << 5) & 0xFFFFFFFF
        self.state = s
        return s / 4294967296.0

    def shuffle(self, lst):
        for i in range(len(lst) - 1, 0, -1):
            j = int(self.next() * (i + 1))
            lst[i], lst[j] = lst[j], lst[i]


def elements_of(mask):
    es = []
    while mask:
        low = mask & -mask
        es.append(low.bit_length() - 1)
        mask ^= low
    return es


def water_fill(u, set_elems, rates):
    """Raise active weights in parallel until a subset saturates.

    Saturated subsets freeze their elements.  Every subset ends
    with weight at most one, so the total is a valid lower bound
    on the size of any cover (a fractional packing)."""
    w = [0.0] * u
    live = [True] * u
    loads = [0.0] * len(set_elems)
    nlive = u
    while nlive:
        step = None
        for i, es in enumerate(set_elems):
            rate_sum = 0.0
            for e in es:
                if live[e]:
                    rate_sum += rates[e]
            if rate_sum:
                room = (1.0 - loads[i]) / rate_sum
                if step is None or room < step:
                    step = room
        if step is None or step <= 1e-15:
            break
        for e in range(u):
            if live[e]:
                w[e] += step * rates[e]
        for i, es in enumerate(set_elems):
            total = 0.0
            for e in es:
                total += w[e]
            loads[i] = total
            if total >= 1.0 - 1e-12:
                for e in es:
                    if live[e]:
                        live[e] = False
                        nlive -= 1
    return sum(w), w


def greedy_cover(full, masks):
    left = full
    picked = []
    while left:
        best, best_gain = None, 0
        for s in masks:
            gain = (s & left).bit_count()
            if gain > best_gain:
                best, best_gain = s, gain
        if best is None:
            return None
        picked.append(best)
        left &= ~best
    return picked


def improve(full, masks, start, rng, rounds):
    """Ruin and recreate: drop a few subsets, repair greedily with
    noise, strip redundant subsets, keep the best cover seen."""
    best = start[:]
    cur = start[:]
    for _ in range(rounds):
        if len(best) <= 1:
            break
        cand = cur[:]
        rng.shuffle(cand)
        cand = cand[2 + int(rng.next() * 3):]
        covered = 0
        for s in cand:
            covered |= s
        left = full & ~covered
        while left:
            pick, pick_key = None, -1.0
            for s in masks:
                gain = (s & left).bit_count()
                if gain:
                    key = gain * (0.7 + 0.6 * rng.next())
                    if key > pick_key:
                        pick, pick_key = s, key
            cand.append(pick)
            left &= ~pick
        i = 0
        while i < len(cand):
            rest = 0
            for j, s in enumerate(cand):
                if j != i:
                    rest |= s
            if rest == full:
                cand.pop(i)
            else:
                i += 1
        if len(cand) < len(best):
            best = cand[:]
        if len(cand) <= len(cur) or rng.next() < 0.1:
            cur = cand
    return best


def coverable(full, masks, by_elem, set_elems, weights, wtotal, slack, k):
    """Can k subsets cover?  Reduced-cost fixing first: a subset
    whose slack exceeds k - wtotal cannot sit in a k-cover."""
    room = k - wtotal
    cand = []
    for lst in by_elem:
        keep = [j for j in lst if slack[j] <= room + 1e-9]
        keep.sort(key=slack.__getitem__)
        cand.append(keep)
    for e in elements_of(full):
        if not cand[e]:
            return False
    scarcest_first = sorted(range(len(by_elem)), key=lambda e: len(cand[e]))
    failed = {}

    def search(left, r, wleft):
        if not left:
            return True
        if r == 0 or wleft > r + 1e-9:
            return False
        if left.bit_count() <= r:
            return True
        seen_r = failed.get(left)
        if seen_r is not None and seen_r >= r:
            return False
        branch = next(e for e in scarcest_first if left >> e & 1)
        tried_gains = []
        for j in cand[branch]:
            gain_mask = masks[j] & left
            if any(gain_mask | g == g for g in tried_gains):
                continue
            tried_gains.append(gain_mask)
            wgain = 0.0
            for e in set_elems[j]:
                if left >> e & 1:
                    wgain += weights[e]
            if search(left & ~masks[j], r - 1, wleft - wgain):
                return True
        if failed.get(left, -1) < r:
            failed[left] = r
        return False

    return search(full, k, wtotal)


def solve_connected(u, masks):
    """Exact minimum for one connected, forced-free instance."""
    full = (1 << u) - 1
    set_elems = [elements_of(m) for m in masks]
    picked = greedy_cover(full, masks)
    ub = len(picked)
    if ub == 1:
        return 1
    wtotal, weights = water_fill(u, set_elems, [1.0] * u)
    lb = math.ceil(wtotal - 1e-9)
    if lb < ub:
        deg = [0] * u
        for es in set_elems:
            for e in es:
                deg[e] += 1
        alt_total, alt_w = water_fill(
            u, set_elems, [1.0 / (deg[e] or 1) for e in range(u)])
        if alt_total > wtotal:
            wtotal, weights = alt_total, alt_w
            lb = math.ceil(wtotal - 1e-9)
    if lb >= ub:
        return ub
    better = improve(full, masks, picked, Rng(1234567), 25)
    ub = min(ub, len(better))
    if lb >= ub:
        return ub
    slack = []
    for es in set_elems:
        load = 0.0
        for e in es:
            load += weights[e]
        slack.append(1.0 - load)
    by_elem = [[] for _ in range(u)]
    for idx, es in enumerate(set_elems):
        for e in es:
            by_elem[e].append(idx)
    for k in range(lb, ub):
        if coverable(full, masks, by_elem, set_elems, weights,
                     wtotal, slack, k):
            return k
    return ub


def solve_one(u, masks):
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if not full:
        return 0
    masks = list({m for m in masks if m})
    # Peel forced subsets: an element in exactly one subset forces it.
    base = 0
    left = full
    while True:
        count = [0] * u
        holder = [0] * u
        for m in masks:
            for e in elements_of(m & left):
                count[e] += 1
                holder[e] = m
        forced = {holder[e] for e in elements_of(left) if count[e] == 1}
        if not forced:
            break
        base += len(forced)
        for m in forced:
            left &= ~m
        if not left:
            return base
    masks = list({m & left for m in masks if m & left})
    # Drop dominated subsets (a subset of another never helps).
    masks.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in masks:
        if not any(m | k == k for k in kept):
            kept.append(m)
    masks = kept
    # Split into connected components over the remaining elements.
    total = base
    rest = masks[:]
    while rest:
        seed = rest.pop()
        comp_mask = seed
        comp = [seed]
        changed = True
        while changed:
            changed = False
            nxt = []
            for m in rest:
                if m & comp_mask:
                    comp.append(m)
                    comp_mask |= m
                    changed = True
                else:
                    nxt.append(m)
            rest = nxt
        # Remap component elements to 0..n-1 for tighter masks.
        elems = elements_of(comp_mask)
        remap = {e: i for i, e in enumerate(elems)}
        sub = []
        for m in comp:
            nm = 0
            for e in elements_of(m):
                nm |= 1 << remap[e]
            sub.append(nm)
        total += solve_connected(len(elems), sub)
    return total


POW2 = [1 << i for i in range(40)]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        u, mcount = nums[pos], nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(mcount):
            k = nums[pos]
            pos += 1
            masks.append(sum(map(POW2.__getitem__, nums[pos:pos + k])))
            pos += k
        answers.append(str(solve_one(u, masks)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()

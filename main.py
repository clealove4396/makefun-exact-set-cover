"""Exact minimum set cover, batch solver.

Reads T instances (U elements, M subsets each) and writes, per instance,
the exact minimum number of subsets covering {0..U-1}, or -1 if some
element is in no subset.

Method (all exact; no heuristic answer is ever returned):
  * subsets as Python int bitmasks;
  * reductions: empty/duplicate subsets dropped, dominated subsets
    (subset of another) dropped, redundant elements dropped (an element
    whose covering subsets all also cover another element), essential
    subsets (sole cover of some element) taken forced;
  * disconnected components solved separately and summed;
  * lower bounds: a greedy maximal packing of pairwise incompatible
    elements, ceil(|rem| / max subset size), and a fractional packing
    bound from dual-ascent element weights;
  * upper bound: greedy covers (by coverage, by dual weight, by
    rare-element weight) with redundant subsets stripped, a
    remove-two-cover-with-one improvement -- these only set the
    starting bound for the proof;
  * exact branch and bound: branch on the uncovered element with the
    fewest covering subsets (static degrees stay exact, since a taken
    subset contains only covered elements), try its covering subsets
    largest-first with dominated candidates removed, prune by the
    packing bound, and memoize remaining masks already proven to need
    more than a given budget.

I/O: on the grader the batch is the single file /input/<id>.in and the
answer goes to /output/<id>.out; locally (no /input) it falls back to
stdin/stdout so `python3 main.py < sample_in.txt` works.
"""

import os
import sys

sys.setrecursionlimit(10000)


def _packing_bound(rem, conflict, order):
    """Greedy maximal set of elements no two of which share a subset.

    Each packed element needs a distinct subset in any cover, so the
    count lower-bounds the cover size of `rem`.
    """
    cnt = 0
    r = rem
    for e in order:
        if (r >> e) & 1:
            cnt += 1
            r &= ~conflict[e]
            if not r:
                break
    return cnt


def _dual_weights(elem_sets, elems, n_masks, orders):
    """Best dual-ascent fractional packing weights over a few orders.

    Feasible weights: every subset's total weight is at most 1, so the
    weight sum over the universe lower-bounds any cover.
    """
    best_w = None
    best_total = -1.0
    for order in orders:
        slack = [1.0] * n_masks
        w = {}
        total = 0.0
        for e in order:
            idxs = elem_sets[e]
            d = slack[idxs[0]]
            for i in idxs[1:]:
                if slack[i] < d:
                    d = slack[i]
            if d > 0.0:
                w[e] = d
                total += d
                for i in idxs:
                    slack[i] -= d
            else:
                w[e] = 0.0
        if total > best_total:
            best_total = total
            best_w = w
    return best_w, best_total


def _greedy(rem, masks, score_w):
    """Greedy cover; score_w None = plain coverage, else element weights."""
    uncovered = rem
    chosen = []
    if score_w is None:
        while uncovered:
            bi = -1
            bc = -1
            for i, m in enumerate(masks):
                c = (m & uncovered).bit_count()
                if c > bc:
                    bc = c
                    bi = i
            chosen.append(bi)
            uncovered &= ~masks[bi]
    else:
        while uncovered:
            bi = -1
            bc = -1.0
            for i, m in enumerate(masks):
                mm = m & uncovered
                if not mm:
                    continue
                c = 0.0
                while mm:
                    lsb = mm & -mm
                    c += score_w.get(lsb.bit_length() - 1, 0.0)
                    mm ^= lsb
                if c > bc:
                    bc = c
                    bi = i
            chosen.append(bi)
            uncovered &= ~masks[bi]
    return chosen


def _strip(rem, masks, chosen):
    """Drop redundant subsets from a cover; return the shorter list."""
    i = 0
    while i < len(chosen):
        rest = 0
        for j, idx in enumerate(chosen):
            if j != i:
                rest |= masks[idx]
        if rest & rem == rem:
            chosen.pop(i)
        else:
            i += 1
    return chosen


def _improve_pairs(rem, masks, chosen):
    """Try replacing two chosen subsets by one; repeat while it works."""
    improved = True
    while improved and len(chosen) > 1:
        improved = False
        for a in range(len(chosen)):
            for b in range(a + 1, len(chosen)):
                rest = 0
                for j, idx in enumerate(chosen):
                    if j != a and j != b:
                        rest |= masks[idx]
                hole = rem & ~rest
                for i, m in enumerate(masks):
                    if m & hole == hole:
                        chosen = [idx for j, idx in enumerate(chosen)
                                  if j != a and j != b]
                        chosen.append(i)
                        improved = True
                        break
                if improved:
                    break
            if improved:
                break
    return chosen


def _solve_component(rem, masks):
    """Exact minimum cover of element mask `rem` using subset masks.

    Assumes every element of `rem` is in some mask.  Masks may contain
    bits outside `rem`; they are restricted first.
    """
    if not rem:
        return 0
    masks = [m & rem for m in masks]
    masks = [m for m in masks if m]
    masks = list(dict.fromkeys(masks))
    masks.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in masks:
        for k in kept:
            if m & ~k == 0:  # m subset of k: dominated
                break
        else:
            kept.append(m)
    masks = kept
    max_size = masks[0].bit_count()
    if max_size == rem.bit_count():
        return 1

    size = rem.bit_length()
    elem_sets = [None] * size
    conflict = [0] * size
    elems = []
    r = rem
    while r:
        lsb = r & -r
        e = lsb.bit_length() - 1
        elems.append(e)
        idxs = [i for i, m in enumerate(masks) if (m >> e) & 1]
        elem_sets[e] = idxs
        c = 0
        for i in idxs:
            c |= masks[i]
        conflict[e] = c
        r ^= lsb
    order = sorted(elems, key=lambda e: conflict[e].bit_count())
    weights, dual_total = _dual_weights(
        elem_sets, elems, len(masks),
        [sorted(elems, key=lambda e: len(elem_sets[e])), order])

    lb = _packing_bound(rem, conflict, order)
    ceil_lb = (rem.bit_count() + max_size - 1) // max_size
    if ceil_lb > lb:
        lb = ceil_lb
    dual_lb = int(dual_total + 1e-7)
    if dual_total - dual_lb > 1e-7:
        dual_lb += 1
    if dual_lb > lb:
        lb = dual_lb

    rare_w = {e: 1.0 / len(elem_sets[e]) for e in elems}
    best = None
    for score_w in (None, weights, rare_w):
        chosen = _strip(rem, masks, _greedy(rem, masks, score_w))
        if best is None or len(chosen) < len(best):
            best = chosen
    best = _strip(rem, masks, _improve_pairs(rem, masks, best))
    ub = len(best)
    if lb >= ub:
        return ub

    deg = [len(elem_sets[e]) if elem_sets[e] else 0 for e in range(size)]
    confcnt = [conflict[e].bit_count() for e in range(size)]
    pack_order = [(1 << e, conflict[e]) for e in order]
    memo = {}
    bestv = [ub]

    def search(r, depth, masks=masks, pack_order=pack_order, deg=deg,
               confcnt=confcnt, elem_sets=elem_sets, memo=memo,
               bestv=bestv, max_size=max_size, lb=lb):
        if not r:
            if depth < bestv[0]:
                bestv[0] = depth
            return
        budget = bestv[0] - 1 - depth
        if budget <= 0:
            return
        if budget == 1:
            for m in masks:
                if m & r == r:
                    bestv[0] = depth + 1
                    return
            return
        seen = memo.get(r)
        if seen is not None and seen >= budget:
            return
        if (r.bit_count() + max_size - 1) // max_size > budget:
            memo[r] = budget
            return
        # Packing bound, with early exit past budget.
        cnt = 0
        rr = r
        for bit, conf in pack_order:
            if rr & bit:
                cnt += 1
                if cnt > budget:
                    memo[r] = budget
                    return
                rr &= ~conf
                if not rr:
                    break
        # Branch on the uncovered element with fewest covering subsets.
        be = -1
        bd = 100
        btie = -1
        rr = r
        while rr:
            lsb = rr & -rr
            e = lsb.bit_length() - 1
            d = deg[e]
            if d < bd or (d == bd and confcnt[e] > btie):
                bd = d
                be = e
                btie = confcnt[e]
            rr ^= lsb
        cand = [masks[i] & r for i in elem_sets[be]]
        cand = [cm for _, _, cm in sorted(
            (-cm.bit_count(), j, cm) for j, cm in enumerate(cand))]
        if len(cand) > 1:
            keptc = []
            for cm in cand:
                for k in keptc:
                    if cm & ~k == 0:  # dominated candidate
                        break
                else:
                    keptc.append(cm)
            cand = keptc
        nd = depth + 1
        for cm in cand:
            search(r & ~cm, nd)
            if bestv[0] <= lb:
                return
        fb = bestv[0] - 1 - depth
        if memo.get(r, -1) < fb:
            memo[r] = fb

    search(rem, 0)
    return bestv[0]


def solve_one(u, masks):
    """Exact answer for one instance, or -1 if uncoverable."""
    full = (1 << u) - 1
    masks = [m for m in masks if m]
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if u == 1:
        return 1

    # Redundant elements: b is redundant if some a != b has every
    # subset covering a also covering b (then covering a covers b).
    incidence = [0] * u
    for i, m in enumerate(masks):
        mm = m
        while mm:
            lsb = mm & -mm
            incidence[lsb.bit_length() - 1] |= 1 << i
            mm ^= lsb
    rem = full
    for b in range(u):
        ib = incidence[b]
        for a in range(u):
            if a == b:
                continue
            ia = incidence[a]
            if ia & ~ib == 0 and (ia != ib or a < b):
                rem &= ~(1 << b)
                break
    masks = [m & rem for m in masks]
    masks = [m for m in masks if m]

    # Essential subsets: sole cover of some remaining element.
    forced = 0
    while rem:
        take = -1
        r = rem
        while r and take < 0:
            lsb = r & -r
            e = lsb.bit_length() - 1
            cnt = 0
            last = -1
            for i, m in enumerate(masks):
                if (m >> e) & 1:
                    cnt += 1
                    last = i
                    if cnt > 1:
                        break
            if cnt == 1:
                take = last
            r ^= lsb
        if take < 0:
            break
        forced += 1
        rem &= ~masks[take]
        masks = [m & rem for m in masks]
        masks = [m for m in masks if m]
    if not rem:
        return forced

    # Split into disconnected components (elements linked by a subset).
    total = forced
    rest = rem
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            grown = comp
            for m in masks:
                if m & frontier:
                    grown |= m
            grown &= rest
            frontier = grown & ~comp
            comp = grown
        comp_masks = [m for m in masks if m & comp]
        total += _solve_component(comp, comp_masks)
        rest &= ~comp
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        out.append(str(solve_one(u, masks)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if len(names) == 1:
        with open(os.path.join("/input", names[0]), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", names[0][:-3] + ".out"), "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()

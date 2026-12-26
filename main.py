"""Exact minimum set cover, blitz edition (U<=40, M<=64 per instance).

Gate contract: read the single /input/<id>.in file, write the
answers to /output/<id>.out (stdout is not read). With no /input
file it falls back to stdin -> stdout for local use. Input is T,
then per instance "U M" and M subset lines; output is one line per
instance: the fewest subsets covering the universe, or -1.

Method: bitmask branch-and-bound over dominated-subset and
dominated-element reductions, rarest-first relabelling, forced
subsets, perturbed-greedy upper bounds, and DFS with MRV branching
pruned by ceiling + packing lower bounds and a transposition memo.
"""
import os
import sys

sys.setrecursionlimit(10000)


def prune_masks(masks):
    """Drop empty/duplicate subsets and any subset contained in another."""
    ordered = sorted({m for m in masks if m}, key=int.bit_count, reverse=True)
    kept = []
    for m in ordered:
        if not any(m & ~k == 0 for k in kept):
            kept.append(m)
    return kept


def drop_dominated_elements(universe, masks):
    """If every subset covering f also covers e, e is redundant.

    Keeps only elements whose covering-subset list is
    inclusion-minimal. Skipped for dense instances, where cover
    lists are rarely comparable.
    """
    total_bits = sum(m.bit_count() for m in masks)
    if universe <= 1 or not masks or total_bits * 20 > 9 * universe * len(masks):
        return universe, masks
    covmask = [0] * universe
    freq = [0] * universe
    for i, m in enumerate(masks):
        while m:
            bit = m & -m
            elem = bit.bit_length() - 1
            covmask[elem] |= 1 << i
            freq[elem] += 1
            m ^= bit
    kept_elems, kept_covs, seen_covs = [], [], set()
    pending, pending_size = [], -1
    for elem in sorted(range(universe), key=freq.__getitem__):
        cov = covmask[elem]
        if freq[elem] != pending_size:
            kept_covs.extend(pending)
            pending, pending_size = [], freq[elem]
        if cov in seen_covs:
            continue
        seen_covs.add(cov)
        if not any(other & ~cov == 0 for other in kept_covs):
            kept_elems.append(elem)
            pending.append(cov)
    if len(kept_elems) == universe:
        return universe, masks
    new_bit = [0] * universe
    for pos, elem in enumerate(kept_elems):
        new_bit[elem] = 1 << pos
    remapped = []
    for m in masks:
        nm = 0
        while m:
            bit = m & -m
            nm |= new_bit[bit.bit_length() - 1]
            m ^= bit
        remapped.append(nm)
    return len(kept_elems), prune_masks(remapped)


def solve_one(universe, masks):
    full = (1 << universe) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = prune_masks(masks)
    if not masks:
        return 0
    universe, masks = drop_dominated_elements(universe, masks)
    full = (1 << universe) - 1
    freq = [0] * universe
    for m in masks:
        while m:
            bit = m & -m
            freq[bit.bit_length() - 1] += 1
            m ^= bit
    new_bit = [0] * universe
    for pos, elem in enumerate(sorted(range(universe), key=freq.__getitem__)):
        new_bit[elem] = 1 << pos
    relabelled = []
    for m in masks:
        nm = 0
        while m:
            bit = m & -m
            nm |= new_bit[bit.bit_length() - 1]
            m ^= bit
        relabelled.append(nm)
    masks = relabelled
    count = len(masks)
    sizes = [m.bit_count() for m in masks]
    cover = [[] for _ in range(universe)]
    for i, m in enumerate(masks):
        while m:
            bit = m & -m
            cover[bit.bit_length() - 1].append(i)
            m ^= bit
    for lst in cover:
        lst.sort(key=lambda i: -sizes[i])
    forced = 0
    uncovered = full
    used = [False] * count
    changed = True
    while changed:
        changed = False
        rest = uncovered
        while rest:
            bit = rest & -rest
            lst = cover[bit.bit_length() - 1]
            if len(lst) == 1 and not used[lst[0]]:
                used[lst[0]] = True
                forced += 1
                uncovered &= ~masks[lst[0]]
                changed = True
            rest ^= bit
    if not uncovered:
        return forced
    co = [0] * universe
    for elem in range(universe):
        merged = 0
        for i in cover[elem]:
            merged |= masks[i]
        co[elem] = merged

    def packing_lb(unc, limit=1 << 30):
        bound = 0
        while unc:
            bit = unc & -unc
            bound += 1
            if bound >= limit:
                return bound
            unc &= ~co[bit.bit_length() - 1]
        return bound

    max_size = max(sizes)
    root_lb = forced + max(-(-uncovered.bit_count() // max_size),
                           packing_lb(uncovered))
    best = count
    seed = 1234567
    for trial in range(14):
        unc, taken = uncovered, forced
        while unc:
            pick, pick_score = -1, -1.0
            for i in range(count):
                gain = (masks[i] & unc).bit_count()
                if not gain:
                    continue
                if trial:
                    seed = (seed * 1103515245 + 12345) & 0x7FFFFFFF
                    score = gain * (0.8 + 0.4 * (seed % 1000) / 1000.0)
                else:
                    score = float(gain)
                if score > pick_score:
                    pick, pick_score = i, score
            unc &= ~masks[pick]
            taken += 1
            if taken >= best:
                break
        if not unc and taken < best:
            best = taken
            if best <= root_lb:
                return best
    seen = {}

    def dfs(unc, depth):
        nonlocal best
        if not unc:
            best = min(best, depth)
            return
        if depth + 1 >= best:
            return
        if seen.get(unc, 1 << 30) <= depth:
            return
        seen[unc] = depth
        if depth + -(-unc.bit_count() // max_size) >= best:
            return
        if depth + packing_lb(unc, best - depth) >= best:
            return
        branch = None
        rest = unc
        while rest:
            bit = rest & -rest
            lst = cover[bit.bit_length() - 1]
            if branch is None or len(lst) < len(branch):
                branch = lst
                if len(lst) <= 2:
                    break
            rest ^= bit
        candidates = sorted((masks[i] & unc for i in branch),
                            key=int.bit_count, reverse=True)
        effective = []
        for eff in candidates:
            if not any(eff & ~other == 0 for other in effective):
                effective.append(eff)
        for eff in effective:
            dfs(unc & ~eff, depth + 1)

    dfs(uncovered, forced)
    return best


def run(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        if pos >= len(numbers):
            break
        universe, subsets = numbers[pos], numbers[pos + 1]
        pos += 2
        masks = []
        for _ in range(subsets):
            k = numbers[pos]
            pos += 1
            mask = 0
            for elem in numbers[pos:pos + k]:
                mask |= 1 << elem
            pos += k
            masks.append(mask)
        answers.append(str(solve_one(universe, masks)))
    return ("\n".join(answers) + "\n").encode()


def main():
    gate = None
    try:
        names = sorted(n for n in os.listdir("/input") if n.endswith(".in"))
        if names:
            gate = names[0]
    except OSError:
        pass
    if gate:
        with open("/input/" + gate, "rb") as fh:
            result = run(fh.read())
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + gate[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()

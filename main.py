"""Exact minimum set cover (U<=40, M<=64): bitmask branch-and-bound with
dominated-set and dominated-element removal, forced sets, rarity-weighted
perturbed-greedy upper bounds improved by 2->1 / 3->2 local search,
packing and ceiling lower bounds, MRV branching and transposition
memoisation. Elements are relabelled rarest-first so the packing bound can
greedily take the lowest uncovered bit (a rarely covered element, whose
co-cover removes few others) in O(bound) instead of scanning every
uncovered element; the cheap ceiling bound is checked before packing,
packing stops as soon as it reaches the pruning limit, and greedy restarts
stop once the upper bound meets the root lower bound."""
import sys
sys.setrecursionlimit(10000)

# Deterministic per-set jitter factors for greedy restarts (M <= 64).
_JITTER = []
_seed = 1234567
for _ in range(13):
    _row = []
    for _ in range(64):
        _seed = (_seed * 1103515245 + 12345) & 0x7fffffff
        _row.append(0.8 + 0.4 * (_seed % 1000) / 1000.0)
    _JITTER.append(_row)

def solve_one(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    def prune_sets(ms):
        # drop empty/duplicate sets and sets contained in another set
        ms = list({m for m in ms if m})
        ms.sort(key=int.bit_count, reverse=True)
        kept = []
        for m in ms:
            for k in kept:
                if m & ~k == 0:
                    break
            else:
                kept.append(m)
        return kept
    masks = prune_sets(masks)
    # Element domination: if every set covering f also covers e
    # (cover[f] subset of cover[e]), covering f automatically covers e, so
    # e can be dropped from the universe. Keeping only inclusion-minimal
    # cover lists shrinks structured instances a lot (intervals, sparse
    # instances with forced sets) and costs O(U^2) bitmask tests otherwise.
    freq = None
    # Skip when sets are very dense: cover lists are then large and almost
    # never inclusion-comparable, so the check would be pure overhead.
    if U > 1 and masks and sum(map(int.bit_count, masks)) * 20 <= 9 * U * len(masks):
        covmask = [0] * U
        freq = [0] * U
        for i, m in enumerate(masks):
            bit = 1 << i
            mm = m
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                covmask[e] |= bit
                freq[e] += 1
                mm ^= b
        # Only a strictly smaller cover list can dominate (equal means the
        # same list, handled by the seen set), so compare group by group.
        kept_elems = []
        kept_covs = []
        seen_covs = set()
        pending = []
        pending_size = -1
        for e in sorted(range(U), key=freq.__getitem__):
            ce = covmask[e]
            if freq[e] != pending_size:
                kept_covs.extend(pending)
                pending = []
                pending_size = freq[e]
            if ce in seen_covs:
                continue
            seen_covs.add(ce)
            for cf in kept_covs:
                if cf & ~ce == 0:
                    break
            else:
                kept_elems.append(e)
                pending.append(ce)
        if len(kept_elems) < U:
            freq = None
            newbit = [0] * U
            for pos, e in enumerate(kept_elems):
                newbit[e] = 1 << pos
            remapped = []
            for m in masks:
                nm = 0
                mm = m
                while mm:
                    b = mm & -mm
                    nm |= newbit[b.bit_length() - 1]
                    mm ^= b
                remapped.append(nm)
            U = len(kept_elems)
            full = (1 << U) - 1
            masks = prune_sets(remapped)
    # Relabel elements rarest-first (bit 0 = covered by fewest kept sets).
    # The packing bound below then picks a good element by taking the lowest
    # uncovered bit, and the MRV scan meets small candidate lists early.
    if U:
        if freq is None:
            freq = [0] * U
            for m in masks:
                mm = m
                while mm:
                    b = mm & -mm
                    freq[b.bit_length() - 1] += 1
                    mm ^= b
        newbit = [0] * U
        for pos, e in enumerate(sorted(range(U), key=freq.__getitem__)):
            newbit[e] = 1 << pos
        remapped = []
        for m in masks:
            nm = 0
            mm = m
            while mm:
                b = mm & -mm
                nm |= newbit[b.bit_length() - 1]
                mm ^= b
            remapped.append(nm)
        masks = remapped
    M = len(masks)
    sizes = [m.bit_count() for m in masks]
    cover = [[] for _ in range(U)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            cover[b.bit_length() - 1].append(i)
            mm ^= b
    for lst in cover:
        lst.sort(key=lambda i: -sizes[i])
    # forced sets: element covered by exactly one set
    forced = 0
    unc0 = full
    changed = True
    used = [False] * M
    while changed:
        changed = False
        u = unc0
        while u:
            b = u & -u
            e = b.bit_length() - 1
            lst = cover[e]
            if len(lst) == 1 and not used[lst[0]]:
                used[lst[0]] = True
                forced += 1
                unc0 &= ~masks[lst[0]]
                changed = True
            u ^= b
    if not unc0:
        return forced
    # co-cover masks per element for the packing bound: co[e] is everything
    # coverable together with e, so greedily picking an uncovered element and
    # deleting its co-cover counts elements no single set can pair up; that
    # count is a lower bound on the sets still needed. Rarest-first labelling
    # makes the lowest uncovered bit a good pick. Stop at `limit`: callers
    # only need to know whether the bound reaches it.
    co = [0] * U
    for e in range(U):
        r = 0
        for i in cover[e]:
            r |= masks[i]
        co[e] = r
    def packing_lb(unc, limit=1 << 30):
        cnt = 0
        u = unc
        while u:
            b = u & -u
            cnt += 1
            if cnt >= limit:
                return cnt
            u &= ~co[b.bit_length() - 1]
        return cnt
    maxsz = max(sizes)
    lb0 = forced + max(-(-unc0.bit_count() // maxsz), packing_lb(unc0))
    # Rarity-weighted greedy upper bounds: a set's score is the sum of
    # 1/freq(e) over uncovered elements e it covers, maintained
    # incrementally (covering e subtracts its weight from every set
    # containing it). This finds noticeably better covers than raw
    # coverage counts, especially on planted/structured instances.
    # Deterministic per-set jitter diversifies the restarts; the best
    # cover itself is kept for the local search below.
    weights = [0.0] * U
    u = unc0
    while u:
        b = u & -u
        e = b.bit_length() - 1
        weights[e] = 1.0 / len(cover[e])
        u ^= b
    base_scores = [0.0] * M
    for i, m in enumerate(masks):
        s = 0.0
        mm = m & unc0
        while mm:
            b = mm & -mm
            s += weights[b.bit_length() - 1]
            mm ^= b
        base_scores[i] = s
    best = M
    best_cover = None
    for trial in range(14):
        scores = base_scores[:]
        jit = _JITTER[trial - 1] if trial else None
        unc = unc0
        chosen = []
        while unc:
            if jit is None:
                bi = scores.index(max(scores))
            else:
                prod = [s * j for s, j in zip(scores, jit)]
                bi = prod.index(max(prod))
            chosen.append(bi)
            new = masks[bi] & unc
            unc &= ~masks[bi]
            if unc and forced + len(chosen) >= best:
                break
            mm = new
            while mm:
                b = mm & -mm
                e = b.bit_length() - 1
                w = weights[e]
                for i in cover[e]:
                    scores[i] -= w
                mm ^= b
            scores[bi] = -1.0
        if not unc and forced + len(chosen) <= best:
            if forced + len(chosen) < best or best_cover is None:
                best = forced + len(chosen)
                best_cover = chosen
            if best <= lb0:
                break
    if best <= lb0:
        return best
    # Local search on the best greedy cover: replace 2 sets by 1 or 3 by 2
    # whenever the elements only they cover ("critical" elements, computed
    # with bit tricks from cover counts) fit into fewer other sets. Only
    # worth its cost on larger instances where the search tree is big, and
    # the result is verified to really cover before it may lower `best`.
    if best_cover is not None and U >= 28:
        C = best_cover[:]
        for _round in range(12):
            if forced + len(C) <= lb0:
                break
            cnt = [0] * U
            for i in C:
                mm = masks[i] & unc0
                while mm:
                    b = mm & -mm
                    cnt[b.bit_length() - 1] += 1
                    mm ^= b
            cnt2 = cnt3 = 0
            u = unc0
            while u:
                b = u & -u
                c = cnt[b.bit_length() - 1]
                if c == 2:
                    cnt2 |= b
                elif c == 3:
                    cnt3 |= b
                u ^= b
            uniq = []
            for i in C:
                um = 0
                mm = masks[i] & unc0
                while mm:
                    b = mm & -mm
                    if cnt[b.bit_length() - 1] == 1:
                        um |= b
                    mm ^= b
                uniq.append(um)
            inC = set(C)
            move = None
            # redundant set, or 2 -> 1
            for a in range(len(C)):
                if not uniq[a]:
                    move = ([a], [])
                    break
            if move is None:
                for a in range(len(C)):
                    ma = masks[C[a]]
                    for bidx in range(a + 1, len(C)):
                        crit = uniq[a] | uniq[bidx] | (ma & masks[C[bidx]] & cnt2)
                        if not crit:
                            continue
                        e0 = (crit & -crit).bit_length() - 1
                        for s in cover[e0]:
                            if s in inC and s != C[a] and s != C[bidx]:
                                continue
                            if crit & ~masks[s] == 0:
                                move = ([a, bidx], [s])
                                break
                        if move:
                            break
                    if move:
                        break
            # 3 -> 2
            if move is None and len(C) >= 3:
                for a in range(len(C)):
                    ma = masks[C[a]]
                    for bidx in range(a + 1, len(C)):
                        mb = masks[C[bidx]]
                        for cidx in range(bidx + 1, len(C)):
                            mc = masks[C[cidx]]
                            crit = (uniq[a] | uniq[bidx] | uniq[cidx]
                                    | (cnt2 & ((ma & mb) | (ma & mc) | (mb & mc)))
                                    | (cnt3 & ma & mb & mc))
                            if not crit:
                                continue
                            e0 = (crit & -crit).bit_length() - 1
                            for s in cover[e0]:
                                if s in inC and s not in (C[a], C[bidx], C[cidx]):
                                    continue
                                rest = crit & ~masks[s]
                                if not rest:
                                    move = ([a, bidx, cidx], [s])
                                    break
                                e1 = (rest & -rest).bit_length() - 1
                                for s2 in cover[e1]:
                                    if s2 == s:
                                        continue
                                    if s2 in inC and s2 not in (C[a], C[bidx], C[cidx]):
                                        continue
                                    if rest & ~masks[s2] == 0:
                                        move = ([a, bidx, cidx], [s, s2])
                                        break
                                if move:
                                    break
                            if move:
                                break
                        if move:
                            break
                    if move:
                        break
            if move is None:
                break
            drop, add = move
            C = [c for j, c in enumerate(C) if j not in drop] + add
        union_c = 0
        for i in C:
            union_c |= masks[i]
        if union_c & unc0 == unc0 and len(set(C)) == len(C):
            if forced + len(C) < best:
                best = forced + len(C)
        if best <= lb0:
            return best
    seen = {}
    ceil_lb = [-(-c // maxsz) for c in range(U + 1)]
    def dfs(unc, depth, masks=masks, cover=cover, co=co, seen=seen,
            ceil_lb=ceil_lb):
        nonlocal best
        if not unc:
            if depth < best:
                best = depth
            return
        if depth + 1 >= best:
            return
        prev = seen.get(unc)
        if prev is not None and prev <= depth:
            return
        seen[unc] = depth
        # cheap ceiling bound first; packing only if that cannot prune.
        # Packing is inlined and stops as soon as it reaches the limit.
        if depth + ceil_lb[unc.bit_count()] >= best:
            return
        limit = best - depth
        p = 0
        u = unc
        while u:
            b = u & -u
            p += 1
            if p >= limit:
                return
            u &= ~co[b.bit_length() - 1]
        # MRV element (rarest-first labelling: small lists come early)
        chosen = None
        chosen_len = 1 << 30
        u = unc
        while u:
            b = u & -u
            lst = cover[b.bit_length() - 1]
            l = len(lst)
            if l < chosen_len:
                chosen = lst
                chosen_len = l
                if l <= 2:
                    break
            u ^= b
        # candidate effective masks; one covering everything ends the node,
        # and with only one set of slack left nothing else can improve best
        effs = []
        for i in chosen:
            eff = masks[i] & unc
            if eff == unc:
                best = depth + 1
                return
            effs.append(eff)
        if depth + 2 >= best:
            return
        if len(effs) > 1:
            effs.sort(key=int.bit_count, reverse=True)
            uniq = []
            for eff in effs:
                for e2 in uniq:
                    if eff & ~e2 == 0:
                        break
                else:
                    uniq.append(eff)
            effs = uniq
        for eff in effs:
            dfs(unc & ~eff, depth + 1)
    dfs(unc0, forced)
    return best

def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    idx = 0
    T = data[idx]; idx += 1
    out = []
    for _ in range(T):
        if idx >= len(data):
            break
        U = data[idx]; M = data[idx + 1]; idx += 2
        masks = []
        for _ in range(M):
            k = data[idx]; idx += 1
            m = 0
            for j in range(k):
                m |= 1 << data[idx + j]
            idx += k
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    sys.stdout.write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()

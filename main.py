import os
import bisect

_mask_cache = {}


def swar_masks(B, lanes):
    key = (B, lanes)
    m = _mask_cache.get(key)
    if m is None:
        R = ((1 << (B * lanes)) - 1) // ((1 << B) - 1)
        H = R << (B - 1)
        FULL = (1 << B) - 1
        ALL = (1 << (B * lanes)) - 1
        m = (R, H, FULL, ALL)
        _mask_cache[key] = m
    return m


def swar_cap(items, W, sumw, sumv):
    Wp = W if W < sumw else sumw
    B = sumv.bit_length() + 1
    if B < 30:
        B = 30
    R, H, FULL, ALL = swar_masks(B, Wp + 1)
    dp = 0
    lowmasks = {}
    Bm1 = B - 1
    for w, v in sorted(items):
        lm = lowmasks.get(w)
        if lm is None:
            lm = ALL ^ ((1 << (w * B)) - 1)
            lowmasks[w] = lm
        cand = ((dp << (w * B)) + v * R) & lm
        t = (cand | H) - dp
        dp += (t ^ H) & (((t & H) >> Bm1) * FULL)
    return (dp >> (Wp * B)) & FULL


def swar_val(items, W, sumv, maxw):
    CAP = W + 1
    B = (CAP + maxw).bit_length() + 1
    R, H, FULL, ALL = swar_masks(B, sumv + 1)
    CAPb = CAP * R
    dp = CAPb - CAP
    lowmasks = {}
    Bm1 = B - 1
    for w, v in items:
        lm = lowmasks.get(v)
        if lm is None:
            low = (1 << (v * B)) - 1
            lm = (ALL ^ low, CAPb & low)
            lowmasks[v] = lm
        cand = (((dp << (v * B)) + w * R) & lm[0]) | lm[1]
        t = (dp | H) - cand
        dp -= (t ^ H) & (((t & H) >> Bm1) * FULL)
    d = ((W * R) | H) - dp
    return ((d & H).bit_length() - 1 - Bm1) // B


def mitm_packed(items, W):
    n = len(items)
    h = n // 2
    SH = 45
    MASK = (1 << 45) - 1

    def frontier_of(part):
        keys = [0]
        for w, v in part:
            add = (w << SH) | v
            keys += [k + add for k in keys]
        keys.sort()
        fw = []
        fv = []
        best = -1
        for k in keys:
            w = k >> SH
            if w > W:
                break
            v = k & MASK
            if v > best:
                fw.append(w)
                fv.append(v)
                best = v
        return fw, fv

    fw2, fv2 = frontier_of(items[h:])
    fw1, fv1 = frontier_of(items[:h])
    ans = 0
    bl = bisect.bisect_right
    for w, v in zip(fw1, fv1):
        t = v + fv2[bl(fw2, W - w) - 1]
        if t > ans:
            ans = t
    return ans


def frontier_abort(items, W, limit=3000):
    fw = [0]
    fv = [0]
    for w, v in items:
        sw = [x + w for x in fw]
        sv = [x + v for x in fv]
        nw = []
        nv = []
        i = 0
        j = 0
        lf = len(fw)
        bestv = -1
        while i < lf or j < lf:
            if j >= lf or (i < lf and fw[i] <= sw[j]):
                cw = fw[i]
                cv = fv[i]
                i += 1
            else:
                cw = sw[j]
                cv = sv[j]
                j += 1
                if cw > W:
                    continue
            if cv > bestv:
                if nw and nw[-1] == cw:
                    nv[-1] = cv
                else:
                    nw.append(cw)
                    nv.append(cv)
                bestv = cv
        fw = nw
        fv = nv
        if len(fw) > limit:
            return None
    return fv[-1]


def topk_filter(items, Wp):
    byw = {}
    for w, v in items:
        lst = byw.get(w)
        if lst is None:
            byw[w] = [v]
        else:
            lst.append(v)
    out = []
    for w, vs in byw.items():
        k = Wp // w
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        for v in vs:
            out.append((w, v))
    return out


def solve_case(items, W):
    u = [(w, v) for w, v in items if w <= W and v > 0]
    if not u:
        return 0
    ws_u, vs_u = zip(*u)
    sumw = sum(ws_u)
    sumv = sum(vs_u)
    if sumw <= W:
        return sumv
    n = len(u)
    if n <= 22:
        return mitm_packed(u, W)
    if n <= 34:
        r = frontier_abort(u, W)
        if r is not None:
            return r
        return mitm_packed(u, W)
    Wp = W if W < sumw else sumw
    cap_ok = n * Wp <= 4000000
    val_ok = n * sumv <= 4000000
    B = sumv.bit_length() + 1
    if B < 30:
        B = 30
    cap_cost = n * ((Wp + 1) * B) if cap_ok else float("inf")
    maxw = max(ws_u)
    Bv = (W + 1 + maxw).bit_length() + 1
    val_cost = n * ((sumv + 1) * Bv) if val_ok else float("inf")
    if val_cost < cap_cost:
        return swar_val(u, W, sumv, maxw)
    if n > 1000:
        u2 = topk_filter(u, Wp)
        if len(u2) < n:
            ws2, vs2 = zip(*u2)
            return swar_cap(u2, W, sum(ws2), sum(vs2))
    return swar_cap(u, W, sumw, sumv)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(in_dir + "/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    T = nums[0]
    idx = 1
    out = []
    for _ in range(T):
        N = nums[idx]
        W = nums[idx + 1]
        idx += 2
        end = idx + 2 * N
        items = list(zip(nums[idx:end:2], nums[idx + 1:end:2]))
        idx = end
        out.append(str(solve_case(items, W)))
    stem = name.rsplit(".", 1)[0] if "." in name else name
    with open(out_dir + "/" + stem + ".out", "wb") as f:
        f.write(("\n".join(out) + "\n").encode())


main()

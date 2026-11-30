import json, math, os
from statistics import median as _md

def _solve(t, v):
    n = len(t)
    y = [math.log(x) for x in v]
    sv = sorted(v)
    bi = -1
    br = 1.4
    for i in range(n - 1):
        if 0 < sv[i] <= 0.25 and i + 1 >= 3:
            r = sv[i + 1] / sv[i]
            if r > br:
                br = r
                bi = i
    if bi >= 0:
        th = math.sqrt(sv[bi] * sv[bi + 1])
        act = [i for i in range(n) if v[i] > th]
    else:
        act = list(range(n))
    at = [t[i] for i in act]
    ay = [y[i] for i in act]
    av = [v[i] for i in act]
    na = len(act)
    if na < 15 or at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    med = _md(av)
    i = na - 1
    while i >= 0 and av[i] > med * 1.25:
        i -= 1
    if 2 <= na - 1 - i <= 5 and at[-1] - at[i + 1] < 7.0:
        return "insufficient_data", None
    B = max(12, min(200, na // 4))
    bins = []
    for b in range(B):
        a0 = b * na // B
        a1 = (b + 1) * na // B
        if a1 <= a0:
            continue
        bins.append((_md(at[a0:a1]), _md(ay[a0:a1]), a1 - a0, at[a0], at[a1 - 1]))
    B = len(bins)
    bt = [q[0] for q in bins]
    by = [q[1] for q in bins]
    bw = [float(q[2]) for q in bins]
    brw = [math.exp(q[1]) for q in bins]
    W = [0.0] * (B + 1)
    T = [0.0] * (B + 1)
    TT = [0.0] * (B + 1)
    Y = [0.0] * (B + 1)
    TY = [0.0] * (B + 1)
    YY = [0.0] * (B + 1)
    C = [0] * (B + 1)
    for i, q in enumerate(bins):
        w = float(q[2])
        tm = q[0]
        yv = q[1]
        W[i + 1] = W[i] + w
        T[i + 1] = T[i] + w * tm
        TT[i + 1] = TT[i] + w * tm * tm
        Y[i + 1] = Y[i] + w * yv
        TY[i + 1] = TY[i] + w * tm * yv
        YY[i + 1] = YY[i] + w * yv * yv
        C[i + 1] = C[i] + q[2]
    def rng(a, b):
        return (W[b] - W[a], T[b] - T[a], TT[b] - TT[a], Y[b] - Y[a], TY[b] - TY[a], YY[b] - YY[a])
    def csse(a, b):
        w, _, _, yy, _, yyy = rng(a, b)
        if w <= 0:
            return 0.0
        r = yyy - yy * yy / w
        return r if r > 0 else 0.0
    def span_ok(a, b, cnt, days):
        return C[b] - C[a] >= cnt and bins[b - 1][4] - bins[a][3] >= days
    sse0 = csse(0, B)
    st = None
    for k in range(1, B):
        if not span_ok(0, k, 6, 10) or not span_ok(k, B, 7, 14):
            continue
        w1, _, _, y1, _, _ = rng(0, k)
        w2, _, _, y2, _, _ = rng(k, B)
        a = y1 / w1
        b = y2 / w2
        if b - a < 0.16:
            continue
        e = csse(0, k) + csse(k, B)
        if st is None or e < st[0]:
            st = (e, k, a, b)
    ri = None
    for k in range(1, B - 1):
        if not span_ok(0, k, 6, 10) or not span_ok(k, B, 7, 14):
            continue
        w1, _, _, y1, _, yy1 = rng(0, k)
        a = y1 / w1
        s1 = yy1 - y1 * y1 / w1
        if s1 < 0:
            s1 = 0.0
        tk = bins[k][0]
        w2, t2, tt2, y2, ty2, yy2 = rng(k, B)
        su = t2 - tk * w2
        suu = tt2 - 2 * tk * t2 + tk * tk * w2
        sz = y2 - a * w2
        suz = ty2 - a * t2 - tk * y2 + a * tk * w2
        szz = yy2 - 2 * a * y2 + a * a * w2
        sl = suz / suu if suu > 1e-12 else 0.0
        if sl <= 0 or sl * (bins[B - 1][0] - tk) < 0.20:
            continue
        s2 = szz - sl * suz
        if s2 < 0:
            s2 = 0.0
        e = s1 + s2
        if ri is None or e < ri[0]:
            ri = (e, k, a, sl)
    rr = None
    for k in range(1, B - 1):
        if not span_ok(0, k, 6, 10) or not span_ok(k, B, 7, 14):
            continue
        wb = sum(bw[j] for j in range(k))
        rb = sum(bw[j] * brw[j] for j in range(k)) / wb
        sw = sum(bw[j] for j in range(k, B))
        st_ = sum(bw[j] * bt[j] for j in range(k, B))
        sy = sum(bw[j] * brw[j] for j in range(k, B))
        sty = sum(bw[j] * bt[j] * brw[j] for j in range(k, B))
        stt = sum(bw[j] * bt[j] * bt[j] for j in range(k, B))
        den = sw * stt - st_ * st_
        if den <= 1e-12:
            continue
        slr = (sw * sty - st_ * sy) / den
        icr = (sy - slr * st_) / sw
        if slr <= 0 or icr + slr * bt[B - 1] - rb < 0.20 * rb:
            continue
        e = 0.0
        for j in range(B):
            pred = rb if j < k else icr + slr * bt[j]
            if pred <= 0:
                pred = 1e-9
            e += bw[j] * (by[j] - math.log(pred)) ** 2
        if rr is None or e < rr[0]:
            rr = (e, k, None, None)
    sp = None
    for k1 in range(1, B - 1):
        if not span_ok(0, k1, 6, 10):
            continue
        if bins[B - 1][4] - bins[k1][3] < 14.0 or C[B] - C[k1] < 7:
            continue
        for k2 in range(k1 + 1, B):
            if C[B] - C[k2] < 3:
                continue
            if C[k2] - C[k1] < 4:
                continue
            if bins[k2 - 1][4] - bins[k1][3] < 2.0:
                continue
            wm, _, _, ym, _, yym = rng(k1, k2)
            wo = W[B] - wm
            yo = Y[B] - ym
            yyo = YY[B] - yym
            if wo <= 0 or wm <= 0:
                continue
            out = yo / wo
            mid = ym / wm
            if mid - out < 0.30:
                continue
            wp, _, _, yp, _, _ = rng(k2, B)
            wa, _, _, ya, _, _ = rng(0, k1)
            post = yp / wp
            pre = ya / wa
            if abs(post - pre) > max(0.30, 0.45 * (mid - out)):
                continue
            eo = yyo - yo * yo / wo
            e = csse(k1, k2) + (eo if eo > 0 else 0.0)
            if sp is None or e < sp[0]:
                sp = (e, k1, k2, out, mid, post)
    cands = []
    if st is not None:
        cands.append((st[0], "step", st))
    if ri is not None:
        cands.append((ri[0], "rise", ri))
    if rr is not None:
        cands.append((rr[0], "rise", rr))
    if sp is not None:
        cands.append((sp[0], "spike", sp))
    def drift(k):
        js = [j for j in range(k + 2, B)]
        if len(js) < 4:
            return 0.0
        sw = sum(bw[j] for j in js)
        st_ = sum(bw[j] * bt[j] for j in js)
        sy = sum(bw[j] * by[j] for j in js)
        sty = sum(bw[j] * bt[j] * by[j] for j in js)
        stt = sum(bw[j] * bt[j] * bt[j] for j in js)
        den = sw * stt - st_ * st_
        if den <= 1e-12:
            return 0.0
        sl = (sw * sty - st_ * sy) / den
        return sl * (bt[js[-1]] - bt[js[0]])
    cands = [c for c in cands if c[0] <= 0.80 * sse0]
    cands = [c for c in cands if c[1] != "rise" or drift(c[2][1]) >= 0.22]
    gl = [False] * na
    for i in range(na):
        nb = ay[max(0, i - 3):i] + ay[i + 1:i + 4]
        if len(nb) >= 2 and abs(ay[i] - _md(nb)) > 0.6:
            gl[i] = True
    ct = [at[i] for i in range(na) if not gl[i]]
    cy = [ay[i] for i in range(na) if not gl[i]]
    def mid_onset(lo_t, hi_t, mid):
        js = [j for j in range(len(ct)) if lo_t <= ct[j] <= hi_t]
        if not js:
            return None
        for j in js:
            if cy[j] >= mid and _md(cy[j:j + 5]) >= mid:
                if j == 0:
                    return ct[j]
                return (ct[j - 1] + ct[j]) / 2
        return None
    def rise_onset(k):
        o = bins[k][0]
        span = at[-1] - at[0]
        early = [j for j in range(B) if bt[j] < at[0] + 0.25 * span]
        if len(early) < 3:
            early = list(range(min(3, B)))
        b0 = sum(bw[j] * brw[j] for j in early) / sum(bw[j] for j in early)
        cj = None
        for j in range(B):
            if brw[j] > b0 * 1.25 and _md(brw[j:min(B, j + 6)]) > b0 * 1.20:
                cj = j
                break
        if cj is None:
            return max(t[0], min(t[-1], o))
        win = [j for j in range(cj, min(B, cj + 6))]
        if len(win) < 3:
            win = [j for j in range(cj, B)][:6]
        if len(win) >= 2:
            sw = sum(bw[j] for j in win)
            st_ = sum(bw[j] * bt[j] for j in win)
            sy = sum(bw[j] * brw[j] for j in win)
            sty = sum(bw[j] * bt[j] * brw[j] for j in win)
            stt = sum(bw[j] * bt[j] * bt[j] for j in win)
            den = sw * stt - st_ * st_
            if den > 1e-12:
                sl2 = (sw * sty - st_ * sy) / den
                ic = (sy - sl2 * st_) / sw
                if sl2 > 0:
                    o = (b0 - ic) / sl2
                    if o < at[0]:
                        o = bins[k][0]
                    o = max(at[0], min(bins[cj][4], o))
        return max(t[0], min(t[-1], o))
    if cands:
        cands.sort(key=lambda x: x[0])
        best = cands[0]
        for c in cands:
            if c[1] == "step" and c[0] <= best[0] * 1.05:
                best = c
                break
        if best[1] == "step" and sp is not None and any(c[1] == "spike" for c in cands):
            if sp[4] - sp[5] >= 0.25:
                best = (sp[0], "spike", sp)
        if best[1] == "step":
            _, k, a, b = best[2]
            mid = (a + b) / 2
            lo_t = bins[max(0, k - 1)][3]
            hi_t = bins[min(B - 1, k)][4]
            o = mid_onset(lo_t, hi_t, mid)
            if o is None:
                o = bins[k][0]
            if drift(k) >= 0.22:
                return "sustained_rise", rise_onset(k)
            return "step_stable", max(t[0], min(t[-1], o))
        if best[1] == "rise":
            _, k, a, sl = best[2]
            return "sustained_rise", rise_onset(k)
        _, k1, k2, out, midv, _post = best[2]
        mid = (out + midv) / 2
        lo_t = bins[max(0, k1 - 1)][3]
        hi_t = bins[min(B - 1, k1)][4]
        o = mid_onset(lo_t, hi_t, mid)
        if o is None:
            o = bins[k1][0]
        return "spike_recovery", max(t[0], min(t[-1], o))
    b0 = _md(by[: max(1, B // 2)])
    j = B - 1
    while j >= 0 and by[j] > b0 + 0.16:
        j -= 1
    if j < B - 1 and j >= 0:
        cnt = sum(bins[q][2] for q in range(j + 1, B))
        pre_last = bins[j][4]
        tail_first = bins[j + 1][3]
        span = at[-1] - (pre_last + tail_first) / 2
        if 2 <= cnt <= 5 and span < 7.0:
            return "insufficient_data", None
    return "no_change", None

def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            with open(os.path.join(ind, name), "r", encoding="utf-8") as f:
                d = json.load(f)
            lab, on = _solve(d["timestamps"], d["values"])
            if on is not None:
                on = round(float(on), 4)
        except Exception:
            lab, on = "insufficient_data", None
        with open(os.path.join(outd, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": lab, "onset_time": on}, separators=(",", ":")) + "\n")

if __name__ == "__main__":
    main()

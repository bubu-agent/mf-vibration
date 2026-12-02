"""Vibration trend classification and onset estimation.

MakeFun entry: classify an irregularly sampled vibration series into
sustained_rise / step_stable / spike_recovery / no_change / insufficient_data
and estimate the onset of any change. Python 3.13 standard library only,
fully deterministic (no clock, no randomness)."""
import bisect, json, math, os

def med(a):
    s = sorted(a)
    n = len(s)
    if n == 0: return float('nan')
    m = n // 2
    return s[m] if n % 2 else (s[m - 1] + s[m]) / 2

def med3(a):
    """Median of 1-3 elements without sorting overhead."""
    if len(a) == 1:
        return a[0]
    if len(a) == 2:
        return (a[0] + a[1]) / 2
    x, y, z = a[0], a[1], a[2]
    if x > y: x, y = y, x
    if y > z: y, z = z, y
    if x > y: x, y = y, x
    return y

def pct_sorted(s, q):
    n = len(s)
    if n == 0: return float('nan')
    i = (n - 1) * q
    lo = int(i); hi = min(lo + 1, n - 1)
    return s[lo] + (s[hi] - s[lo]) * (i - lo)

GAP = 1.45

def floor_split(t, v):
    """Active mask. Largest log-gap split with spike/step guards. O(n log n)."""
    sv = sorted(set(v))
    if len(sv) < 2:
        return [True] * len(v)
    # prefix counts of values <= each distinct value
    from collections import Counter
    cnt = Counter(v)
    pref = []
    run = 0
    for x in sv:
        run += cnt[x]
        pref.append(run)
    n = len(v)
    cands = []
    for i in range(len(sv) - 1):
        lo, hi = sv[i], sv[i + 1]
        if lo <= 0: continue
        r = hi / lo
        if r >= GAP and pref[i] >= 2 and (n - pref[i]) >= 5:
            cands.append((r, lo, hi, i))
    cands.sort(key=lambda c: -c[0])
    for r, lo, hi, i in cands:
        L_t = [tt for tt, vv in zip(t, v) if vv <= lo]
        U_t = [tt for tt, vv in zip(t, v) if vv >= hi]
        L_v = sorted(vv for vv in v if vv <= lo)
        if len(L_v) >= 10:
            stable = pct_sorted(L_v, 0.9) / max(pct_sorted(L_v, 0.1), 1e-300) <= 2.5
            spanL = L_t[-1] - L_t[0] if L_t else 0.0
            spanU = U_t[-1] - U_t[0] if U_t else 0.0
            if stable and spanL > 0 and spanU < 0.4 * spanL and len(U_t) < 0.4 * len(L_t):
                continue  # spike/transient gap, not a floor
            lmin, lmax = L_t[0], L_t[-1]
            umin, umax = U_t[0], U_t[-1]
            inter = max(0.0, min(lmax, umax) - max(lmin, umin))
            if stable and r < 2.0 and pct_sorted(L_v, 0.9) / max(pct_sorted(L_v, 0.1), 1e-300) <= 1.6 \
               and spanU > 0 and inter < 0.1 * spanU:
                continue  # two stable levels in disjoint ranges = a step
        thr = math.sqrt(lo * hi)
        return [x > thr for x in v]
    return [True] * len(v)

def remove_glitches(t, v, active):
    """Clean mask among active readings: drop isolated readings far from BOTH sides."""
    idx = [i for i in range(len(t)) if active[i]]
    keep = set(idx)
    lv = [math.log(v[i]) for i in idx]
    n = len(idx)
    for k in range(n):
        i = idx[k]
        prev = lv[max(0, k - 3):k]
        nxt = lv[k + 1:k + 4]
        if prev and nxt:
            pm, nm = med3(prev), med3(nxt)
            if abs(lv[k] - pm) > math.log(2.5) and abs(lv[k] - nm) > math.log(2.5):
                keep.discard(i)
        elif prev or nxt:
            side = prev if prev else nxt
            if abs(lv[k] - med3(side)) > math.log(4.0):
                keep.discard(i)
    return [i in keep for i in range(len(t))]

def binned(t, v, mask, width):
    """Single-pass time bins of median log-value: [(center, med_log, count)]."""
    pts = sorted((tt, math.log(vv)) for tt, vv, m in zip(t, v, mask) if m)
    if not pts: return []
    t0 = pts[0][0]; t1 = pts[-1][0]
    span = t1 - t0
    if span <= 0:
        return [(t0, med([y for _, y in pts]), len(pts))]
    nb = max(1, int(math.ceil(span / width)))
    out = []
    j = 0
    for b in range(nb):
        a = t0 + b * width; z = a + width
        ys = []
        while j < len(pts) and pts[j][0] < z:
            if pts[j][0] >= a:
                ys.append(pts[j][1])
            j += 1
        # points exactly at t1 fall in the last bin
        if b == nb - 1:
            while j < len(pts):
                ys.append(pts[j][1]); j += 1
        if ys:
            out.append(((a + min(z, t1)) / 2, med(ys), len(ys)))
    return out

def level_in(t, v, mask, a, b):
    ys = [math.log(vv) for tt, vv, m in zip(t, v, mask) if m and a <= tt < b]
    return math.exp(med(ys)) if ys else None

def bin_level(bins, a, b):
    ys = [x[1] for x in bins if a <= x[0] < b]
    return math.exp(med(ys)) if ys else None

def fit_models(bins, width):
    n = len(bins)
    best_step = None
    for k in range(1, n):
        a = med([b[1] for b in bins[:k]])
        b_ = med([b[1] for b in bins[k:]])
        cost = sum(abs(x[1] - a) for x in bins[:k]) + sum(abs(x[1] - b_) for x in bins[k:])
        if best_step is None or cost < best_step[0]:
            best_step = (cost, k, a, b_)
    best_knee = None
    for k in range(1, n):
        tau = bins[k][0] - width / 2
        a = med([b[1] for b in bins[:k]])
        xs = [b[0] - tau for b in bins[k:]]
        ys = [b[1] - a for b in bins[k:]]
        den = sum(x * x for x in xs)
        s = max(0.0, sum(x * y for x, y in zip(xs, ys)) / den) if den > 0 else 0.0
        cost = sum(abs(x[1] - a) for x in bins[:k]) + sum(abs(y - s * x) for x, y in zip(xs, ys))
        if best_knee is None or cost < best_knee[0]:
            best_knee = (cost, k, a, s)
    return best_step, best_knee

def spike_test(tc, vc, L0, t1, t_all=None, active=None):
    """Detect a genuine spike on raw active-clean readings.

    Returns (onset, info) or None. An excursion is a run of readings above
    1.35*L0 (grouped across gaps < 4 days). A restart transient (right after
    an inactive stretch, or at the very start) needs a stronger bar. Among
    passing excursions the highest peak wins. A pure sampling gap (no floor
    readings inside) is NOT a restart: only gaps containing inactive/floor
    readings count.
    """
    thr = L0 * 1.35
    n = len(tc)
    exc = []
    cur = []
    for k in range(n):
        if vc[k] > thr:
            if cur and tc[k] - tc[cur[-1]] > 4.0:
                exc.append(cur); cur = []
            cur.append(k)
    if cur: exc.append(cur)
    gaps = []
    for k in range(1, n):
        if tc[k] - tc[k - 1] >= 5.0:
            gaps.append((tc[k - 1], tc[k]))
    # restart gaps: only those containing an inactive (floor) reading
    if t_all is not None and active is not None:
        floor_t = [tt for tt, m in zip(t_all, active) if not m]
        rgaps = []
        for g0, g1 in gaps:
            if any(g0 < tt < g1 for tt in floor_t):
                rgaps.append((g0, g1))
        gaps = rgaps
    best = None
    for grp in exc:
        if len(grp) < 3: continue
        t_start = tc[grp[0]]; t_end = tc[grp[-1]]
        span_e = t_end - t_start
        peak = max(vc[k] for k in grp)
        if peak < L0 * 1.6: continue
        after = [k for k in range(grp[-1] + 1, n)]
        if len(after) < 4: continue
        # return: the next readings after the excursion, however far (a gap may
        # separate the spike from its recovery, as in dev-7: 40 days)
        ret = [vc[k] for k in after[:10]]
        if len(ret) < 4: continue
        ret_med = med(ret)
        if ret_med > L0 * 1.4: continue
        restart_adj = False
        if t_start < 5.0: restart_adj = True
        for g0, g1 in gaps:
            if 0 <= t_start - g1 <= 2.0:
                restart_adj = True
        if restart_adj and not (len(grp) >= 8 and span_e >= 4.0):
            continue
        if span_e < 1.0 and len(grp) < 5: continue
        if best is None or peak > best[0]:
            best = (peak, grp, t_start, span_e, ret_med)
    if best is None:
        return None
    peak, grp, t_start, span_e, ret_med = best
    # effective start: the first excursion reading that is followed by another
    # excursion reading within 2 days (skips a lone early blip grouped in by
    # the 4-day rule); onset is the midpoint to the previous reading only if
    # that reading is close, else the effective start itself
    k0 = grp[0]
    for j in range(len(grp) - 1):
        if tc[grp[j + 1]] - tc[grp[j]] <= 2.0:
            k0 = grp[j]
            break
    else:
        k0 = grp[0]
    if k0 == 0 or tc[k0] - tc[k0 - 1] > 4.0:
        onset = tc[k0]
    else:
        onset = (tc[k0 - 1] + tc[k0]) / 2
    return onset, {'peak': peak, 'count': len(grp), 'span': span_e, 'ret': ret_med}

def refine_onset(tc, vc, tau0, label, width, la, lb):
    """Local change-point search around tau0.

    la/lb are the coarse fit's global pre/post log-levels. A candidate only
    counts if its local pre-level matches the global pre-level (this stops a
    flat stretch inside the new regime from winning) and, for a step, its
    local post-level matches the global post-level. Cost is the mean absolute
    residual so window truncation cannot win cheaply.
    """
    y = [math.log(x) for x in vc]
    W = max(20.0, 5.0 * width)
    lo = tau0 - W - 28.0; hi = tau0 + W + 28.0
    seg = [(tt, yy) for tt, yy in zip(tc, y) if lo <= tt <= hi]
    if len(seg) < 8:
        return tau0
    st = [tt for tt, _ in seg]; sy = [yy for _, yy in seg]
    tlo = seg[0][0]; thi = seg[-1][0]
    cands = []
    c = math.ceil(max(tlo, tau0 - W) * 2) / 2
    while c <= min(thi, tau0 + W):
        cands.append(c); c += 0.5
    if not cands:
        return tau0
    best = None
    for tau in cands:
        i_pre = bisect.bisect_left(st, tau - 7.0); j_pre = bisect.bisect_left(st, tau)
        i_p7 = j_pre; j_p7 = bisect.bisect_left(st, tau + 7.0)
        i_pa = bisect.bisect_left(st, tau - 14.0); j_pa = j_pre
        i_po = j_pre; j_po = bisect.bisect_left(st, tau + 28.0)
        pre = sy[i_pre:j_pre]; post7 = sy[i_p7:j_p7]
        pre_all = sy[i_pa:j_pa]; post_all = list(zip(st[i_po:j_po], sy[i_po:j_po]))
        if len(pre) < 3 or len(post7) < 3 or len(pre_all) < 5 or len(post_all) < 5:
            continue
        a = med(pre)
        # the pre-onset level may drift (dev-1 drifts +24% before onset), so the
        # rise case allows a wider match than the step case
        if abs(a - la) > (0.35 if label != 'step_stable' else 0.2):
            continue
        if label == 'step_stable':
            b = med(post7)
            if lb is not None and abs(b - lb) > 0.25:
                continue
            cost = (sum(abs(yy - a) for yy in pre_all)
                    + sum(abs(yy - b) for _, yy in post_all)) / (len(pre_all) + len(post_all))
        else:
            # rise: fit a quadratic in log over the post window (intercept fixed
            # at the pre-level a). A line mis-specifies accelerating/slowing
            # rises (their log-slope is 0 / maximal at the onset), which biases
            # the change point; a quadratic lets the slope evolve.
            xs = [(tt - tau) / 28.0 for tt, _ in post_all]; ys = [yy - a for _, yy in post_all]
            s11 = sum(x * x for x in xs); s12 = sum(x ** 3 for x in xs); s22 = sum(x ** 4 for x in xs)
            r1 = sum(x * yy for x, yy in zip(xs, ys)); r2 = sum(x * x * yy for x, yy in zip(xs, ys))
            det = s11 * s22 - s12 * s12
            if abs(det) < 1e-12:
                continue
            b = (r1 * s22 - r2 * s12) / det
            c = (s11 * r2 - s12 * r1) / det
            if b < 0.0 or b + 2.0 * c < 0.0 or b + c < math.log(1.2):
                continue
            # NOTE: ys is already shifted by -a, so the residual is |ys - (b*w + c*w^2)|
            cost = (sum(abs(yy - a) for yy in pre_all)
                    + sum(abs(yysh - (b * x + c * x * x)) for x, yysh in zip(xs, ys))) / (len(pre_all) + len(post_all))
        if best is None or cost < best[0]:
            best = (cost, tau)
    return best[1] if best else tau0

def classify(t, v):
    n = len(t)
    active = floor_split(t, v)
    aidx = [i for i in range(n) if active[i]]
    if len(aidx) < 15:
        return 'insufficient_data', None, {'reason': 'A: active<15', 'n_active': len(aidx)}
    ta = [t[i] for i in aidx]
    if ta[-1] - ta[0] < 14:
        return 'insufficient_data', None, {'reason': 'B: active span<14', 'span': ta[-1] - ta[0]}
    clean = remove_glitches(t, v, active)
    cidx = [i for i in range(n) if clean[i]]
    tc = [t[i] for i in cidx]; vc = [v[i] for i in cidx]
    span = tc[-1] - tc[0]
    width = min(10.0, max(1.0, span / 40.0))
    bins = binned(t, v, clean, width)
    if len(bins) < 3:
        return 'no_change', None, {'reason': 'too few bins'}
    t0, t1 = tc[0], tc[-1]
    L0 = level_in(t, v, clean, t0, t0 + 0.25 * span)
    if L0 is None:
        return 'no_change', None, {}
    # ---- spike test on raw readings ----
    sp = spike_test(tc, vc, L0, t1, t, active)
    if sp is not None:
        onset, sinfo = sp
        return 'spike_recovery', onset, {'L0': L0, 'peak': sinfo['peak'],
                                         'count': sinfo['count'], 'span_e': sinfo['span'],
                                         'ret': sinfo['ret']}
    # ---- change-point fits on bins ----
    (sc, ks, la, lb), (kc, kk, ka, kslope) = fit_models(bins, width)
    tau_step = bins[ks][0] - width / 2
    tau_knee = bins[kk][0] - width / 2
    ratio = math.exp(lb - la)
    info = {'L0': L0, 'tau_step': tau_step, 'tau_knee': tau_knee,
            'pre': math.exp(la), 'post': math.exp(lb), 'ratio': ratio,
            'step_cost': sc, 'knee_cost': kc}
    if ratio < 1.15:
        return 'no_change', None, info
    # ---- step vs rise (bin medians over wide windows) ----
    rise = False
    dpost = t1 - tau_step
    mid_level = bin_level(bins, tau_step + 0.15 * dpost, tau_step + 0.45 * dpost)
    end_level = bin_level(bins, t1 - 0.3 * dpost, t1 + 1e-9)
    if mid_level and end_level and end_level > 1.2 * mid_level:
        rise = True
    info['mid_level'] = mid_level; info['end_level'] = end_level
    pb = [(b[0], b[1]) for b in bins if b[0] >= tau_step + 0.5 * dpost]
    if len(pb) >= 3:
        mx = med([x for x, _ in pb]); my = med([y for _, y in pb])
        den = sum((x - mx) ** 2 for x, _ in pb)
        slope = sum((x - mx) * (y - my) for x, y in pb) / den if den > 0 else 0.0
        total_rise = math.exp(slope * (t1 - (tau_step + 0.5 * dpost))) if slope > 0 else 1.0
        info['last_half_rise'] = total_rise
        if total_rise > 1.2:
            rise = True
    if kc < 0.9 * sc:
        rise = True
    label = 'sustained_rise' if rise else 'step_stable'
    tau0 = tau_knee if rise else tau_step
    onset = refine_onset(tc, vc, tau0, label, width, ka if rise else la, lb if not rise else None)
    # ---- confirmation / rule C (on the refined onset) ----
    pre = [i for i in aidx if t[i] < onset]
    post = [i for i in cidx if t[i] >= onset]
    post_elev = [i for i in post if v[i] > math.exp(la) * 1.15]
    if len(pre) < 6 or (pre and t[pre[-1]] - t[pre[0]] < 10):
        return 'insufficient_data', None, dict(info, reason='pre-onset support <6 or <10d', onset=onset)
    post_span = (t[post[-1]] - t[post[0]]) if post else 0.0
    if len(post) >= 7 and post_span >= 14:
        pass
    else:
        if 2 <= len(post_elev) <= 5 and post_elev:
            last_pre = t[pre[-1]]
            first_elev = t[post_elev[0]]
            mid = (last_pre + first_elev) / 2
            if ta[-1] - mid < 7:
                return 'insufficient_data', None, dict(info, reason='C: late departure 2-5 elev, <7d', onset=onset)
        return 'insufficient_data', None, dict(info, reason='unconfirmed change (ambiguous zone)', onset=onset)
    return label, onset, info



def validate(t_raw, v_raw):
    """Parse and validate one raw series -> (t, v) float lists, or None.

    A series is usable only when both sides have matching length >= 4,
    every entry coerces to a finite float, every value is > 0, and the
    timestamps are finite, strictly increasing, and span > 0 time.
    Anything else is malformed input, not a classifiable signal.
    """
    if len(t_raw) < 4 or len(t_raw) != len(v_raw):
        return None
    try:
        t = [float(x) for x in t_raw]
        v = [float(x) for x in v_raw]
    except (TypeError, ValueError):
        return None
    if not all(math.isfinite(x) for x in t) or not all(math.isfinite(x) for x in v):
        return None
    if any(vv <= 0 for vv in v):
        return None
    if any(t[i] <= t[i - 1] for i in range(1, len(t))):
        return None
    if t[-1] - t[0] <= 0:
        return None
    return t, v


def solve_one(data):
    """Classify one case dict -> (label, onset_time or None)."""
    parsed = validate(data.get('timestamps') or [], data.get('values') or [])
    if parsed is None:
        return 'insufficient_data', None
    t, v = parsed
    label, onset, _info = classify(t, v)
    if onset is not None:
        # onset must lie within the inclusive input time range
        onset = min(max(onset, t[0]), t[-1])
    else:
        onset = None
    if label not in ('sustained_rise', 'step_stable', 'spike_recovery'):
        onset = None
    return label, onset


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith('.in'))
    for fn in names:
        stem = fn[:-3]
        with open(os.path.join(in_dir, fn), 'r', encoding='utf-8') as fh:
            data = json.loads(fh.read())
        label, onset = solve_one(data)
        with open(os.path.join(out_dir, stem + '.out'), 'w', encoding='utf-8') as fh:
            fh.write(json.dumps({'label': label, 'onset_time': onset}) + '\n')


if __name__ == '__main__':
    main()

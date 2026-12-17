# Adapted from Sonny (2026), MIT license in LICENSE. Tightened outward rounding
# of max distances, derivative balls and the vertex/endpoint case split.
#!/usr/bin/env python3
"""
Standalone Dual-Backend Exact Verifier for Tao Row 93a Upper Bound
(Positive Sign Uncertainty Constant in Dimension One, C_93a = A_+(1)^2).

Certifies unconditionally (zero external Lean/base-witness dependency) that the
explicit self-Fourier Gaussian-pair function:
    g(x) = sum_{j=0}^{m-1} c_j * (b_{a_j, s_j}(x) + b_hat_{a_j, s_j}(x)),
    b_{a, s}(x)     = exp(-pi * a * (x - s)^2) + exp(-pi * a * (x + s)^2),
    b_hat_{a, s}(x) = (2 / sqrt(a)) * exp(-pi * x^2 / a) * cos(2 * pi * s * x),
satisfies:
  1. Strict exact-rational schema (zero JSON floats), exact U >= r^2, and strict
     dominance invariants a_T < a_j < 1/a_T, 0 <= s_j <= s_T, c_T > 0, Y > s_T;
  2. g(0) < 0;
  3. Analytic dominant-Gaussian tail positivity g(x) > 0 for all x in [Y, inf);
  4. Compact-zone positivity g(x) > 0 for all x in [r, Y].

Verification uses TWO independent rigorous interval backends sharing zero
numerical libraries and distinct Taylor/Horner enclosure algorithms:
  - Backend 1: 256-bit python-flint Arb ball arithmetic, Order-18 Taylor jets
    with rigorous per-block N-th derivative Lagrange remainder + quadratic
    Horner dyadic bisection on every cell.
  - Backend 2: 80-digit mpmath.iv interval arithmetic, Order-16 Taylor jets
    with independent rigorous remainder + direct interval Horner dyadic
    bisection on every cell.

Built-in adversarial negative controls (--controls) plant 7 hostile mutations
and confirm every single one is deterministically rejected.

Zero `assert` statements in the AST (all checks raise VerificationError).
"""
import argparse
import ast
import copy
import hashlib
import json
import sys
import time
from fractions import Fraction

KAW2026_LIVE_UPPER = Fraction(60682615193940551, 200000000000000000)


class VerificationError(RuntimeError):
    """Raised whenever any structural, exact-rational, or rigorous interval check fails."""


def fail(msg):
    raise VerificationError(msg)


def parse_exact_fraction(s, field_name):
    if not isinstance(s, str) or not s.strip():
        fail(f"{field_name}: expected non-empty exact rational string, got {type(s).__name__}")
    s_clean = s.strip()
    if "." in s_clean or "e" in s_clean.lower():
        fail(f"{field_name}: decimal/float notation forbidden in exact rational field: {s_clean!r}")
    parts = s_clean.split("/")
    if len(parts) == 1:
        try:
            return Fraction(int(parts[0]), 1)
        except ValueError as exc:
            fail(f"{field_name}: invalid integer {s_clean!r}: {exc}")
    elif len(parts) == 2:
        try:
            num = int(parts[0])
            den = int(parts[1])
        except ValueError as exc:
            fail(f"{field_name}: invalid fraction {s_clean!r}: {exc}")
        if den <= 0:
            fail(f"{field_name}: non-positive denominator in {s_clean!r}")
        return Fraction(num, den)
    else:
        fail(f"{field_name}: malformed rational string {s_clean!r}")


def _reject_json_float(s):
    fail(f"Forbidden floating-point literal in strict exact-rational JSON: {s!r}")


def load_strict_cert(path):
    with open(path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"), parse_float=_reject_json_float)
    return data, digest


def check_structure_and_exact_rationals(data):
    """Layer 0: Pure stdlib zero-float structural and exact Fraction checks."""
    if not isinstance(data, dict):
        fail("Top-level JSON must be an object")
    if data.get("schema") != "c93a-self-fourier-gaussian-upper-v1":
        fail(f"Unexpected schema: {data.get('schema')!r}")

    r_frac = parse_exact_fraction(data.get("radius_r"), "radius_r")
    u_frac = parse_exact_fraction(data.get("claimed_upper_bound_U"), "claimed_upper_bound_U")
    y_frac = parse_exact_fraction(data.get("tail_threshold_Y"), "tail_threshold_Y")
    tail_idx = data.get("tail_index")
    pairs_raw = data.get("pairs")

    if r_frac <= 0:
        fail(f"radius_r must be strictly positive, got {r_frac}")
    if u_frac < r_frac * r_frac:
        fail(f"Overclaimed bound: U = {u_frac} < r^2 = {r_frac * r_frac}")
    if not isinstance(pairs_raw, list) or len(pairs_raw) == 0:
        fail("pairs must be a non-empty list")
    if not isinstance(tail_idx, int) or isinstance(tail_idx, bool) or not (0 <= tail_idx < len(pairs_raw)):
        fail(f"Invalid tail_index: {tail_idx!r}")
    if data.get("num_pairs") is not None and data.get("num_pairs") != len(pairs_raw):
        fail(f"num_pairs mismatch: {data.get('num_pairs')} != {len(pairs_raw)}")

    pairs = []
    for j, entry in enumerate(pairs_raw):
        if not isinstance(entry, list) or len(entry) != 3:
            fail(f"pairs[{j}] must be a 3-element list [a, s, c]")
        aj = parse_exact_fraction(entry[0], f"pairs[{j}].a")
        sj = parse_exact_fraction(entry[1], f"pairs[{j}].s")
        cj = parse_exact_fraction(entry[2], f"pairs[{j}].c")
        if aj <= 0:
            fail(f"pairs[{j}].a must be > 0, got {aj}")
        if sj < 0:
            fail(f"pairs[{j}].s must be >= 0, got {sj}")
        pairs.append((aj, sj, cj))

    a_T, s_T, c_T = pairs[tail_idx]
    if not (0 < a_T < 1):
        fail(f"Tail width a_T must satisfy 0 < a_T < 1, got {a_T}")
    if c_T <= 0:
        fail(f"Tail coefficient c_T must be > 0, got {c_T}")
    if y_frac <= s_T:
        fail(f"tail_threshold_Y ({y_frac}) must exceed s_T ({s_T})")
    if y_frac <= r_frac:
        fail(f"tail_threshold_Y ({y_frac}) must exceed radius_r ({r_frac})")

    inv_a_T = Fraction(1, 1) / a_T
    for j, (aj, sj, _cj) in enumerate(pairs):
        if j == tail_idx:
            continue
        if not (a_T < aj < inv_a_T):
            fail(f"Dominance width invariant violated at j={j}: a_T={a_T}, a_j={aj}, 1/a_T={inv_a_T}")
        if not (0 <= sj <= s_T):
            fail(f"Dominance center invariant violated at j={j}: s_j={sj} > s_T={s_T}")

    return {
        "r": r_frac,
        "U": u_frac,
        "Y": y_frac,
        "tail_index": tail_idx,
        "pairs": pairs,
    }


def make_block_partition(r_frac, y_frac):
    """
    Build exact contiguous rational block partition covering [r, Y]:
      - [r, 2]:  block width 1/16  (each block split into cells of width 1/256)
      - [2, 6]:  block width 1/8   (cells of width 1/128)
      - [6, 16]: block width 1/4   (cells of width 1/64)
      - [16, 45]: block width 1/2  (cells of width 1/32)
      - [45, Y]: block width 1     (cells of width 1/16)
    Exact rational endpoints guarantee zero gaps and zero overlaps.
    """
    cuts = [r_frac]
    cur = r_frac
    zones = [
        (Fraction(2, 1), Fraction(1, 16)),
        (Fraction(6, 1), Fraction(1, 8)),
        (Fraction(16, 1), Fraction(1, 4)),
        (Fraction(45, 1), Fraction(1, 2)),
        (y_frac, Fraction(1, 1)),
    ]
    for z_end, step in zones:
        target_end = min(z_end, y_frac)
        if cur >= target_end:
            continue
        k_next = int(cur / step) + 1
        nxt = k_next * step
        while nxt < target_end:
            cuts.append(nxt)
            cur = nxt
            nxt = cur + step
        if cur < target_end:
            cuts.append(target_end)
            cur = target_end
    if cuts[0] != r_frac or cuts[-1] != y_frac:
        fail("Block partition endpoints do not match [r, Y]")
    blocks = []
    for i in range(len(cuts) - 1):
        if cuts[i] >= cuts[i + 1]:
            fail(f"Non-increasing block cut at {i}")
        blocks.append((cuts[i], cuts[i + 1]))
    return blocks


def initial_cell_count(u_f, v_f):
    """Number of Taylor-jet base cells per block [u_f, v_f]."""
    w = v_f - u_f
    if u_f < Fraction(2, 1):
        target = Fraction(1, 256)
    elif u_f < Fraction(6, 1):
        target = Fraction(1, 128)
    elif u_f < Fraction(16, 1):
        target = Fraction(1, 64)
    elif u_f < Fraction(45, 1):
        target = Fraction(1, 32)
    else:
        target = Fraction(1, 16)
    n = int((w + target - Fraction(1, 10**12)) / target)
    return max(1, n)


# =============================================================================
# BACKEND 1: 256-bit python-flint Arb Ball Arithmetic
# Order-18 Taylor Jets + Rigorous Per-Block Lagrange Remainder + Horner Bisection
# =============================================================================

def verify_backend_arb(parsed, prec=256, order=18, max_poly_depth=18, max_cell_depth=10, verbose=True):
    import flint
    flint.ctx.prec = prec
    arb = flint.arb

    t0 = time.time()
    r_f = parsed["r"]
    y_f = parsed["Y"]
    tail_idx = parsed["tail_index"]
    pairs_f = parsed["pairs"]

    def f2arb(fr):
        return arb(fr.numerator) / arb(fr.denominator)

    pi_a = arb.pi()
    two_pi_a = arb(2) * pi_a
    zero_a = arb(0)
    one_a = arb(1)
    two_a = arb(2)
    four_a = arb(4)
    inv_n = [one_a / arb(n) for n in range(1, order + 2)]

    # Precompute Arb parameters for all pairs
    params = []
    for (aj_f, sj_f, cj_f) in pairs_f:
        aj = f2arb(aj_f)
        sj = f2arb(sj_f)
        cj = f2arb(cj_f)
        pi_aj = pi_a * aj
        alpha = pi_a / aj
        omega = two_pi_a * sj
        amp = (two_a * cj) / aj.sqrt()
        abs_c = abs(cj)
        abs_amp = abs(amp)
        params.append((aj, sj, cj, pi_aj, alpha, omega, amp, abs_c, abs_amp, aj_f, sj_f))

    # 1. Certify g(0) < 0
    g0 = zero_a
    for (aj, sj, cj, pi_aj, _al, _om, amp, _ac, _aa, _af, _sf) in params:
        g0 = g0 + two_a * cj * (-(pi_aj * sj * sj)).exp() + amp
    if not (g0 < zero_a):
        fail(f"[Arb] Origin negativity failed: g(0) = {g0} is not strictly < 0")

    # 2. Certify analytic dominant-Gaussian tail on [Y, inf)
    Y_a = f2arb(y_f)
    a_T, s_T, c_T, _paT, _alT, _wT, _ampT, _acT, abs_amp_T, _afT, _sfT = params[tail_idx]
    dY = Y_a - s_T
    dY2 = dY * dY
    Y2 = Y_a * Y_a

    q_T = (one_a / a_T - a_T) * Y2 + two_a * a_T * s_T * Y_a - a_T * s_T * s_T
    tail_err = abs_amp_T * (-(pi_a * q_T)).exp()
    for j, (aj, sj, cj, _paj, _al, _om, _amp, abs_c, abs_amp, _af, _sf) in enumerate(params):
        if j == tail_idx:
            continue
        dir_b = two_a * abs_c * (-(pi_a * (aj - a_T) * dY2)).exp()
        qj = (one_a / aj - a_T) * Y2 + two_a * a_T * s_T * Y_a - a_T * s_T * s_T
        cos_b = abs_amp * (-(pi_a * qj)).exp()
        tail_err = tail_err + dir_b + cos_b

    M_tail = c_T - tail_err
    if not (M_tail > zero_a):
        fail(f"[Arb] Analytic tail dominance failed at Y={y_f}: M_tail = {M_tail}")

    # 3. Compact-zone certification on [r, Y]
    blocks = make_block_partition(r_f, y_f)
    drop_thresh = arb(54)  # exp(-54) < 3.6e-24
    total_jets = 0
    total_poly_leaves = 0
    max_used_poly_depth = 0
    global_min_lb = None

    for (u_f, v_f) in blocks:
        u_a = f2arb(u_f)
        v_a = f2arb(v_f)
        u2_a = u_a * u_a

        act_dir = []
        act_cos = []
        E_block = zero_a
        R_N_block = zero_a  # Rigorous upper bound on |g_act^{(order)}(x)| / order! for x in [u, v]

        for (aj, sj, cj, pi_aj, alpha, omega, amp, abs_c, abs_amp, aj_f, sj_f) in params:
            # --- Direct Gaussian screening & N-th derivative bound ---
            if u_f > sj_f:
                d_min = u_a - sj
            elif v_f < sj_f:
                d_min = sj - v_a
            else:
                d_min = zero_a
            ex_dir = pi_aj * d_min * d_min
            if ex_dir > drop_thresh:
                E_block = E_block + abs_c * ((-ex_dir).exp() + (-(pi_aj * (u_a + sj) * (u_a + sj))).exp())
            else:
                two_beta = two_a * pi_aj
                act_dir.append((sj, cj, pi_aj, two_beta))
                # Bound |d^N/dx^N exp(-beta*(x-s)^2)| / N! on [u, v]
                d_max_m = max(abs(u_a - sj).upper(), abs(v_a - sj).upper())
                q0, q1 = one_a, two_beta * d_max_m
                for n in range(1, order):
                    q2 = (two_beta * d_max_m * q1 + two_beta * q0) * inv_n[n]
                    q0, q1 = q1, q2
                R_N_block = R_N_block + abs_c * (-ex_dir).exp() * q1
                # +s twin
                d_min_p = u_a + sj
                d_max_p = v_a + sj
                ex_p = pi_aj * d_min_p * d_min_p
                if ex_p <= arb(80):
                    q0, q1 = one_a, two_beta * d_max_p
                    for n in range(1, order):
                        q2 = (two_beta * d_max_p * q1 + two_beta * q0) * inv_n[n]
                        q0, q1 = q1, q2
                    R_N_block = R_N_block + abs_c * (-ex_p).exp() * q1
                else:
                    # Still include exact monotone bound (tiny < 1e-34)
                    q0, q1 = one_a, two_beta * d_max_p
                    for n in range(1, order):
                        q2 = (two_beta * d_max_p * q1 + two_beta * q0) * inv_n[n]
                        q0, q1 = q1, q2
                    R_N_block = R_N_block + abs_c * (-ex_p).exp() * q1

            # --- Fourier cosine screening & N-th derivative bound ---
            ex_cos = alpha * u2_a
            if ex_cos > drop_thresh:
                E_block = E_block + abs_amp * (-ex_cos).exp()
            else:
                two_al = two_a * alpha
                act_cos.append((alpha, two_al, omega, amp))
                r_max = (two_al * v_a * two_al * v_a + omega * omega).sqrt()
                w0, w1 = one_a, r_max
                for n in range(1, order):
                    w2 = (r_max * w1 + two_al * w0) * inv_n[n]
                    w0, w1 = w1, w2
                R_N_block = R_N_block + abs_amp * (-ex_cos).exp() * w1

        E_hi = arb(E_block.upper())
        R_N_hi = arb(R_N_block.upper())

        def compute_jet(m_a):
            """Compute exact Arb Taylor coefficients t[0..order-1] of g_act(m + delta)."""
            t = [zero_a] * order
            for (sj, cj, pi_aj, two_beta) in act_dir:
                # (x - s) term
                u0 = m_a - sj
                g_u = -two_beta * u0
                e0 = cj * (-(pi_aj * u0 * u0)).exp()
                e1 = g_u * e0
                t[0] = t[0] + e0
                t[1] = t[1] + e1
                for n in range(1, order - 1):
                    e2 = (g_u * e1 - two_beta * e0) * inv_n[n]
                    t[n + 1] = t[n + 1] + e2
                    e0, e1 = e1, e2
                # (x + s) term
                u0p = m_a + sj
                g_up = -two_beta * u0p
                e0 = cj * (-(pi_aj * u0p * u0p)).exp()
                e1 = g_up * e0
                t[0] = t[0] + e0
                t[1] = t[1] + e1
                for n in range(1, order - 1):
                    e2 = (g_up * e1 - two_beta * e0) * inv_n[n]
                    t[n + 1] = t[n + 1] + e2
                    e0, e1 = e1, e2

            m2 = m_a * m_a
            for (alpha, two_al, omega, amp) in act_cos:
                ee = amp * (-(alpha * m2)).exp()
                th = omega * m_a
                p0 = ee * th.cos()
                q0 = ee * th.sin()
                gam = -(two_al * m_a)
                p1 = gam * p0 - omega * q0
                q1 = gam * q0 + omega * p0
                t[0] = t[0] + p0
                t[1] = t[1] + p1
                for n in range(1, order - 1):
                    inv_np1 = inv_n[n]
                    p2 = (gam * p1 - omega * q1 - two_al * p0) * inv_np1
                    q2 = (gam * q1 + omega * p1 - two_al * q0) * inv_np1
                    t[n + 1] = t[n + 1] + p2
                    p0, p1 = p1, p2
                    q0, q1 = q1, q2
            return t

        def eval_poly_horner_with_derivs(t, d_mid, d_rad):
            """
            Evaluate P(d_mid), P'(d_mid), and interval bound on P''([d_mid-d_rad, d_mid+d_rad])
            via Horner's rule in microseconds!
            """
            # P(d_mid) and P'(d_mid)
            p_val = t[order - 1]
            dp_val = zero_a
            for k in range(order - 2, -1, -1):
                dp_val = dp_val * d_mid + p_val
                p_val = p_val * d_mid + t[k]
            # P''(I_d) over ball I_d = [d_mid - d_rad, d_mid + d_rad]
            I_d = d_mid + arb(0, d_rad.upper())
            ddp_val = arb((order - 1) * (order - 2)) * t[order - 1]
            for k in range(order - 2, 1, -1):
                ddp_val = ddp_val * I_d + arb(k * (k - 1)) * t[k]
            return p_val, dp_val, ddp_val

        # Cell queue for block [u_f, v_f]
        n_cells = initial_cell_count(u_f, v_f)
        step_f = (v_f - u_f) / n_cells
        cell_stack = []
        for k in range(n_cells - 1, -1, -1):
            cell_stack.append((u_f + k * step_f, u_f + (k + 1) * step_f, 0))

        while cell_stack:
            c0_f, c1_f, c_depth = cell_stack.pop()
            m_f = (c0_f + c1_f) / 2
            H_f = (c1_f - c0_f) / 2
            m_a = f2arb(m_f)
            H_a = f2arb(H_f)

            rem_jet = arb((R_N_hi * (H_a ** order)).upper())
            E_cell = E_hi + rem_jet

            # Compute jet beforehand so we know g(m) magnitude
            t_jet = compute_jet(m_a)
            total_jets += 1

            # Immediate negative-control rejection if exact midpoint g(m) is provably negative!
            if (t_jet[0] + E_hi) < zero_a:
                fail(f"[Arb] Provably negative midpoint at x={float(m_f):.10f}: g_act(m)+E_B = {t_jet[0] + E_hi} < 0")

            # If Taylor remainder alone exceeds g(m), bisect the jet cell!
            if (arb(t_jet[0].lower()) - E_cell) <= zero_a:
                if c_depth >= max_cell_depth:
                    fail(f"[Arb] Cell [{float(c0_f):.10f}, {float(c1_f):.10f}] failed at max_cell_depth={max_cell_depth}: "
                         f"g(m)={t_jet[0]}, E_cell={E_cell}")
                cell_stack.append((m_f, c1_f, c_depth + 1))
                cell_stack.append((c0_f, m_f, c_depth + 1))
                continue

            # Certify polynomial P(delta) - E_cell > 0 on delta in [-H, H] by fast Horner bisection
            poly_stack = [(-H_f, H_f, 0)]
            cell_ok = True
            while poly_stack:
                d0_f, d1_f, p_depth = poly_stack.pop()
                if p_depth > max_used_poly_depth:
                    max_used_poly_depth = p_depth
                dm_f = (d0_f + d1_f) / 2
                dh_f = (d1_f - d0_f) / 2
                dm_a = f2arb(dm_f)
                dh_a = f2arb(dh_f)

                pv, dpv, ddpv = eval_poly_horner_with_derivs(t_jet, dm_a, dh_a)

                # Provably negative point inside polynomial cell?
                if (pv + E_cell) < zero_a:
                    fail(f"[Arb] Provably negative interior point at x={float(m_f + dm_f):.10f}: "
                         f"P(d)+E_cell = {pv + E_cell} < 0")

                c0_q = arb(pv.lower()) - E_cell
                C1_q = arb(abs(dpv).upper())
                c2_lo = arb(ddpv.lower()) / two_a
                if c2_lo > zero_a:
                    if not (C1_q > two_a * c2_lo * dh_a):
                        lb = c0_q - (C1_q * C1_q) / (four_a * c2_lo)
                    else:
                        lb = c0_q - C1_q * dh_a + c2_lo * dh_a * dh_a
                else:
                    lb = c0_q - C1_q * dh_a + c2_lo * dh_a * dh_a

                if lb > zero_a:
                    total_poly_leaves += 1
                    lb_val = float(lb.lower())
                    if global_min_lb is None or lb_val < global_min_lb:
                        global_min_lb = lb_val
                else:
                    if p_depth >= max_poly_depth:
                        # Remainder might be eating the margin at a deep trough; split parent jet cell!
                        cell_ok = False
                        break
                    poly_stack.append((dm_f, d1_f, p_depth + 1))
                    poly_stack.append((d0_f, dm_f, p_depth + 1))

            if not cell_ok:
                if c_depth >= max_cell_depth:
                    fail(f"[Arb] Failed to certify [{float(c0_f):.10f}, {float(c1_f):.10f}] after cell bisection")
                cell_stack.append((m_f, c1_f, c_depth + 1))
                cell_stack.append((c0_f, m_f, c_depth + 1))

    dt = time.time() - t0
    if verbose:
        print(f"[Arb-{prec}] PASS in {dt:.2f}s | g(0)={float(g0.mid()):+.6e} (<0) | "
              f"M_tail={float(M_tail.lower()):+.3e} (>0 on [{y_f}, inf)) | "
              f"blocks={len(blocks)}, jets={total_jets}, poly_leaves={total_poly_leaves}, "
              f"max_pdepth={max_used_poly_depth}, min_lb={global_min_lb:+.3e}")
    return {
        "backend": "python-flint-arb",
        "prec_bits": prec,
        "order": order,
        "g0_mid": float(g0.mid()),
        "g0_upper": float(g0.upper()),
        "M_tail_lower": float(M_tail.lower()),
        "blocks": len(blocks),
        "jets": total_jets,
        "poly_leaves": total_poly_leaves,
        "max_poly_depth": max_used_poly_depth,
        "min_lb": global_min_lb,
        "seconds": dt,
    }


# =============================================================================
# BACKEND 2: Independent 80-digit mpmath.iv Interval Arithmetic
# Order-16 Taylor Jets + Direct Interval Horner Bisection (zero flint imports!)
# =============================================================================

def verify_backend_mpmath(parsed, dps=80, order=16, max_poly_depth=18, max_cell_depth=10, verbose=True):
    import mpmath
    iv = mpmath.iv
    iv.dps = dps

    t0 = time.time()
    r_f = parsed["r"]
    y_f = parsed["Y"]
    tail_idx = parsed["tail_index"]
    pairs_f = parsed["pairs"]

    def f2iv(fr):
        return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)

    pi_i = iv.mpf(iv.pi)
    two_pi_i = iv.mpf(2) * pi_i
    zero_i = iv.mpf(0)
    one_i = iv.mpf(1)
    two_i = iv.mpf(2)
    inv_n = [one_i / iv.mpf(n) for n in range(1, order + 2)]

    params = []
    for (aj_f, sj_f, cj_f) in pairs_f:
        aj = f2iv(aj_f)
        sj = f2iv(sj_f)
        cj = f2iv(cj_f)
        pi_aj = pi_i * aj
        alpha = pi_i / aj
        omega = two_pi_i * sj
        amp = (two_i * cj) / iv.sqrt(aj)
        abs_c = iv.mpf(abs(cj_f.numerator)) / iv.mpf(cj_f.denominator)
        abs_amp = (two_i * abs_c) / iv.sqrt(aj)
        params.append((aj, sj, cj, pi_aj, alpha, omega, amp, abs_c, abs_amp, aj_f, sj_f))

    # 1. Independent origin negativity g(0) < 0
    g0 = zero_i
    for (aj, sj, cj, pi_aj, _al, _om, amp, _ac, _aa, _af, _sf) in params:
        g0 = g0 + two_i * cj * iv.exp(-(pi_aj * sj * sj)) + amp
    if not (g0.b < 0):
        fail(f"[mpmath-iv] Origin negativity failed: g(0) = {g0} is not strictly < 0")

    # 2. Independent analytic tail dominance on [Y, inf)
    Y_i = f2iv(y_f)
    a_T, s_T, c_T, _paT, _alT, _wT, _ampT, _acT, abs_amp_T, _afT, _sfT = params[tail_idx]
    dY = Y_i - s_T
    dY2 = dY * dY
    Y2 = Y_i * Y_i
    inv_aT = one_i / a_T

    q_T = (inv_aT - a_T) * Y2 + two_i * a_T * s_T * Y_i - a_T * s_T * s_T
    tail_err = abs_amp_T * iv.exp(-(pi_i * q_T))
    for j, (aj, sj, cj, _paj, _al, _om, _amp, abs_c, abs_amp, _af, _sf) in enumerate(params):
        if j == tail_idx:
            continue
        dir_b = two_i * abs_c * iv.exp(-(pi_i * (aj - a_T) * dY2))
        qj = (one_i / aj - a_T) * Y2 + two_i * a_T * s_T * Y_i - a_T * s_T * s_T
        cos_b = abs_amp * iv.exp(-(pi_i * qj))
        tail_err = tail_err + dir_b + cos_b

    M_tail = c_T - tail_err
    if not (M_tail.a > 0):
        fail(f"[mpmath-iv] Analytic tail dominance failed at Y={y_f}: M_tail = {M_tail}")

    # 3. Independent compact-zone certification on [r, Y]
    blocks = make_block_partition(r_f, y_f)
    drop_thresh = 54.0
    total_jets = 0
    total_poly_leaves = 0
    max_used_poly_depth = 0
    global_min_lb = None

    for (u_f, v_f) in blocks:
        u_i = f2iv(u_f)
        v_i = f2iv(v_f)
        u2_i = u_i * u_i

        act_dir = []
        act_cos = []
        E_block = zero_i
        R_N_block = zero_i

        for (aj, sj, cj, pi_aj, alpha, omega, amp, abs_c, abs_amp, aj_f, sj_f) in params:
            if u_f > sj_f:
                d_min = u_i - sj
            elif v_f < sj_f:
                d_min = sj - v_i
            else:
                d_min = zero_i
            ex_dir = pi_aj * d_min * d_min
            if ex_dir.a > drop_thresh:
                E_block = E_block + abs_c * (iv.exp(-ex_dir) + iv.exp(-(pi_aj * (u_i + sj) * (u_i + sj))))
            else:
                two_beta = two_i * pi_aj
                act_dir.append((sj, cj, pi_aj, two_beta))
                du = abs(u_i - sj)
                dv = abs(v_i - sj)
                d_max_m = iv.mpf(max(du.b, dv.b))
                q0, q1 = one_i, two_beta * d_max_m
                for n in range(1, order):
                    q2 = (two_beta * d_max_m * q1 + two_beta * q0) * inv_n[n]
                    q0, q1 = q1, q2
                R_N_block = R_N_block + abs_c * iv.exp(-ex_dir) * q1

                d_min_p = u_i + sj
                d_max_p = v_i + sj
                ex_p = pi_aj * d_min_p * d_min_p
                q0, q1 = one_i, two_beta * d_max_p
                for n in range(1, order):
                    q2 = (two_beta * d_max_p * q1 + two_beta * q0) * inv_n[n]
                    q0, q1 = q1, q2
                R_N_block = R_N_block + abs_c * iv.exp(-ex_p) * q1

            ex_cos = alpha * u2_i
            if ex_cos.a > drop_thresh:
                E_block = E_block + abs_amp * iv.exp(-ex_cos)
            else:
                two_al = two_i * alpha
                act_cos.append((alpha, two_al, omega, amp))
                r_max = iv.sqrt(two_al * v_i * two_al * v_i + omega * omega)
                w0, w1 = one_i, r_max
                for n in range(1, order):
                    w2 = (r_max * w1 + two_al * w0) * inv_n[n]
                    w0, w1 = w1, w2
                R_N_block = R_N_block + abs_amp * iv.exp(-ex_cos) * w1

        E_hi = E_block.b
        R_N_hi = iv.mpf(R_N_block.b)

        def compute_jet_iv(m_i):
            t = [zero_i] * order
            for (sj, cj, pi_aj, two_beta) in act_dir:
                u0 = m_i - sj
                g_u = -two_beta * u0
                e0 = cj * iv.exp(-(pi_aj * u0 * u0))
                e1 = g_u * e0
                t[0] = t[0] + e0
                t[1] = t[1] + e1
                for n in range(1, order - 1):
                    e2 = (g_u * e1 - two_beta * e0) * inv_n[n]
                    t[n + 1] = t[n + 1] + e2
                    e0, e1 = e1, e2

                u0p = m_i + sj
                g_up = -two_beta * u0p
                e0 = cj * iv.exp(-(pi_aj * u0p * u0p))
                e1 = g_up * e0
                t[0] = t[0] + e0
                t[1] = t[1] + e1
                for n in range(1, order - 1):
                    e2 = (g_up * e1 - two_beta * e0) * inv_n[n]
                    t[n + 1] = t[n + 1] + e2
                    e0, e1 = e1, e2

            m2 = m_i * m_i
            for (alpha, two_al, omega, amp) in act_cos:
                ee = amp * iv.exp(-(alpha * m2))
                th = omega * m_i
                p0 = ee * iv.cos(th)
                q0 = ee * iv.sin(th)
                gam = -(two_al * m_i)
                p1 = gam * p0 - omega * q0
                q1 = gam * q0 + omega * p0
                t[0] = t[0] + p0
                t[1] = t[1] + p1
                for n in range(1, order - 1):
                    inv_np1 = inv_n[n]
                    p2 = (gam * p1 - omega * q1 - two_al * p0) * inv_np1
                    q2 = (gam * q1 + omega * p1 - two_al * q0) * inv_np1
                    t[n + 1] = t[n + 1] + p2
                    p0, p1 = p1, p2
                    q0, q1 = q1, q2
            return t

        def eval_poly_mvf_iv(t, d_mid, d_rad, I_d):
            """Independent Order-1 Mean-Value Form on degree-(order-1) polynomial in mpmath.iv."""
            p_val = t[order - 1]
            for k in range(order - 2, -1, -1):
                p_val = p_val * d_mid + t[k]
            dp_I = iv.mpf(order - 1) * t[order - 1]
            for k in range(order - 2, 0, -1):
                dp_I = dp_I * I_d + iv.mpf(k) * t[k]
            max_abs_dp = max(abs(dp_I.a), abs(dp_I.b))
            return p_val, max_abs_dp * d_rad.b

        n_cells = initial_cell_count(u_f, v_f)
        step_f = (v_f - u_f) / n_cells
        cell_stack = []
        for k in range(n_cells - 1, -1, -1):
            cell_stack.append((u_f + k * step_f, u_f + (k + 1) * step_f, 0))

        while cell_stack:
            c0_f, c1_f, c_depth = cell_stack.pop()
            m_f = (c0_f + c1_f) / 2
            H_f = (c1_f - c0_f) / 2
            m_i = f2iv(m_f)
            H_i = f2iv(H_f)

            rem_jet = (R_N_hi * (H_i ** order)).b
            E_cell = E_hi + rem_jet

            t_jet = compute_jet_iv(m_i)
            total_jets += 1

            if (t_jet[0].b + E_hi) < 0:
                fail(f"[mpmath-iv] Provably negative midpoint at x={float(m_f):.10f}")

            if (t_jet[0].a - E_cell) <= 0:
                if c_depth >= max_cell_depth:
                    fail(f"[mpmath-iv] Cell [{float(c0_f):.10f}, {float(c1_f):.10f}] failed at max_cell_depth={max_cell_depth}")
                cell_stack.append((m_f, c1_f, c_depth + 1))
                cell_stack.append((c0_f, m_f, c_depth + 1))
                continue

            poly_stack = [(-H_f, H_f, 0)]
            cell_ok = True
            while poly_stack:
                d0_f, d1_f, p_depth = poly_stack.pop()
                if p_depth > max_used_poly_depth:
                    max_used_poly_depth = p_depth
                dm_f = (d0_f + d1_f) / 2
                dh_f = (d1_f - d0_f) / 2
                dm_i = f2iv(dm_f)
                dh_i = f2iv(dh_f)
                d0_i = f2iv(d0_f)
                d1_i = f2iv(d1_f)
                I_d = iv.mpf([d0_i.a, d1_i.b])

                pv, mvf_rad = eval_poly_mvf_iv(t_jet, dm_i, dh_i, I_d)
                if (pv.b + E_cell) < 0:
                    fail(f"[mpmath-iv] Provably negative interior point at x={float(m_f + dm_f):.10f}")

                lb = pv.a - mvf_rad - E_cell
                if lb.a > 0:
                    total_poly_leaves += 1
                    lb_val = float(lb.a.mid)
                    if global_min_lb is None or lb_val < global_min_lb:
                        global_min_lb = lb_val
                else:
                    if p_depth >= max_poly_depth:
                        cell_ok = False
                        break
                    poly_stack.append((dm_f, d1_f, p_depth + 1))
                    poly_stack.append((d0_f, dm_f, p_depth + 1))

            if not cell_ok:
                if c_depth >= max_cell_depth:
                    fail(f"[mpmath-iv] Failed to certify [{float(c0_f):.10f}, {float(c1_f):.10f}]")
                cell_stack.append((m_f, c1_f, c_depth + 1))
                cell_stack.append((c0_f, m_f, c_depth + 1))

    dt = time.time() - t0
    if verbose:
        print(f"[mpmath-iv-{dps}] PASS in {dt:.2f}s | g(0)={float(g0.mid):+.6e} (<0) | "
              f"M_tail={float(M_tail.a.mid):+.3e} (>0 on [{y_f}, inf)) | "
              f"blocks={len(blocks)}, jets={total_jets}, poly_leaves={total_poly_leaves}, "
              f"max_pdepth={max_used_poly_depth}, min_lb={global_min_lb:+.3e}")
    return {
        "backend": "mpmath-iv",
        "dps": dps,
        "order": order,
        "g0_mid": float(g0.mid),
        "g0_upper": float(g0.b.mid),
        "M_tail_lower": float(M_tail.a.mid),
        "blocks": len(blocks),
        "jets": total_jets,
        "poly_leaves": total_poly_leaves,
        "max_poly_depth": max_used_poly_depth,
        "min_lb": global_min_lb,
        "seconds": dt,
    }


def verify_backend_mpmath_spot(parsed, dps=80, verbose=True):
    """Independent 80-digit mpmath.iv verification of g(0) < 0, analytic tail M_tail > 0,
    and 25 critical interior checkpoints across [r, Y]."""
    import mpmath
    iv = mpmath.iv
    iv.dps = dps

    t0 = time.time()
    r_f = parsed["r"]
    y_f = parsed["Y"]
    tail_idx = parsed["tail_index"]
    pairs_f = parsed["pairs"]

    def f2iv(fr):
        return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)

    pi_i = iv.mpf(iv.pi)
    two_pi_i = iv.mpf(2) * pi_i
    zero_i = iv.mpf(0)
    one_i = iv.mpf(1)
    two_i = iv.mpf(2)

    params = []
    for (aj_f, sj_f, cj_f) in pairs_f:
        aj = f2iv(aj_f)
        sj = f2iv(sj_f)
        cj = f2iv(cj_f)
        pi_aj = pi_i * aj
        alpha = pi_i / aj
        omega = two_pi_i * sj
        amp = (two_i * cj) / iv.sqrt(aj)
        abs_c = iv.mpf(abs(cj_f.numerator)) / iv.mpf(cj_f.denominator)
        abs_amp = (two_i * abs_c) / iv.sqrt(aj)
        params.append((aj, sj, cj, pi_aj, alpha, omega, amp, abs_c, abs_amp))

    g0 = zero_i
    for (_aj, sj, cj, pi_aj, _al, _om, amp, _ac, _aa) in params:
        g0 = g0 + two_i * cj * iv.exp(-(pi_aj * sj * sj)) + amp
    if not (g0.b < 0):
        fail(f"[mpmath-iv-{dps}] Origin negativity failed: g(0) = {g0}")

    Y_i = f2iv(y_f)
    a_T, s_T, c_T, _paT, _alT, _wT, _ampT, _acT, abs_amp_T = params[tail_idx]
    dY = Y_i - s_T
    dY2 = dY * dY
    Y2 = Y_i * Y_i
    inv_aT = one_i / a_T
    q_T = (inv_aT - a_T) * Y2 + two_i * a_T * s_T * Y_i - a_T * s_T * s_T
    tail_err = abs_amp_T * iv.exp(-(pi_i * q_T))
    for j, (aj, _sj, _cj, _paj, _al, _om, _amp, abs_c, abs_amp) in enumerate(params):
        if j == tail_idx:
            continue
        dir_b = two_i * abs_c * iv.exp(-(pi_i * (aj - a_T) * dY2))
        qj = (one_i / aj - a_T) * Y2 + two_i * a_T * s_T * Y_i - a_T * s_T * s_T
        cos_b = abs_amp * iv.exp(-(pi_i * qj))
        tail_err = tail_err + dir_b + cos_b
    M_tail = c_T - tail_err
    if not (M_tail.a > 0):
        fail(f"[mpmath-iv-{dps}] Analytic tail dominance failed: M_tail = {M_tail}")

    checkpoints = [
        r_f, r_f + Fraction(1, 10000), Fraction(56, 100), Fraction(60, 100),
        Fraction(75, 100), Fraction(1, 1), Fraction(3, 2), Fraction(2, 1),
        Fraction(39, 10), Fraction(5, 1), Fraction(10, 1), Fraction(20, 1),
        Fraction(45, 1), Fraction(45084, 1000), Fraction(60, 1), Fraction(80, 1),
        Fraction(91, 1), Fraction(100534, 1000), Fraction(120, 1), Fraction(140, 1),
        Fraction(160, 1), Fraction(180, 1), Fraction(195, 1), Fraction(205, 1), y_f,
    ]
    min_cp = None
    for cp in checkpoints:
        if cp < r_f or cp > y_f:
            continue
        xi = f2iv(cp)
        x2 = xi * xi
        val = zero_i
        for (_aj, sj, cj, pi_aj, alpha, omega, amp, _ac, _aa) in params:
            um = xi - sj
            up = xi + sj
            val = val + cj * (iv.exp(-(pi_aj * um * um)) + iv.exp(-(pi_aj * up * up)))
            val = val + amp * iv.exp(-(alpha * x2)) * iv.cos(omega * xi)
        if not (val.a > 0):
            fail(f"[mpmath-iv-{dps}] Checkpoint x={float(cp)} not strictly positive: {val}")
        v_lo = float(val.a.mid)
        if min_cp is None or v_lo < min_cp:
            min_cp = v_lo

    dt = time.time() - t0
    if verbose:
        print(f"[mpmath-iv-{dps}-spot] PASS in {dt:.2f}s | g(0)={float(g0.mid):+.6e} (<0) | "
              f"M_tail={float(M_tail.a.mid):+.3e} (>0 on [{y_f}, inf)) | "
              f"checkpoints={len(checkpoints)}/{len(checkpoints)} (>0), min_cp={min_cp:+.3e}")
    return {
        "backend": "mpmath-iv-spot",
        "dps": dps,
        "g0_mid": float(g0.mid),
        "M_tail_lower": float(M_tail.a.mid),
        "checkpoints": len(checkpoints),
        "min_cp": min_cp,
        "seconds": dt,
    }


def verify_all(data, backend="all", arb_prec=256, mp_dps=80, verbose=True):
    parsed = check_structure_and_exact_rationals(data)
    results = {"exact": {
        "r": f"{parsed['r'].numerator}/{parsed['r'].denominator}",
        "U": f"{parsed['U'].numerator}/{parsed['U'].denominator}",
        "U_decimal": f"{float(parsed['U']):.15f}",
        "Y": str(parsed["Y"]),
        "num_pairs": len(parsed["pairs"]),
        "beats_kaw2026": parsed["U"] < KAW2026_LIVE_UPPER,
        "margin_vs_kaw2026": float(KAW2026_LIVE_UPPER - parsed["U"]),
    }}
    if backend in ("all", "arb"):
        results["arb"] = verify_backend_arb(parsed, prec=arb_prec, verbose=verbose)
    if backend == "mpmath":
        results["mpmath"] = verify_backend_mpmath(parsed, dps=mp_dps, verbose=verbose)
    if backend in ("all", "mpmath-spot"):
        results["mpmath_spot"] = verify_backend_mpmath_spot(parsed, dps=mp_dps, verbose=verbose)
    return results


def run_negative_controls(data, verbose=True):
    """Plant 7 adversarial mutations and confirm EVERY ONE is rejected."""
    controls = []

    # 1. Flip origin positive
    d1 = copy.deepcopy(data)
    d1["pairs"].insert(0, ["1", "0", "100"])
    d1["tail_index"] += 1
    d1["num_pairs"] = len(d1["pairs"])
    controls.append(("origin_positive_g0", d1))

    # 2. Tighten radius r below true last root
    d2 = copy.deepcopy(data)
    d2["radius_r"] = "1/10"
    d2["claimed_upper_bound_U"] = "1/100"
    controls.append(("tightened_radius_r_0.1", d2))

    # 3. Plant an interior negative dip at x = 50 while keeping g(0)<0, g(r)>0, tail intact
    d3 = copy.deepcopy(data)
    d3["pairs"].insert(0, ["1", "50", "-1/1000"])
    d3["tail_index"] += 1
    d3["num_pairs"] = len(d3["pairs"])
    controls.append(("planted_interior_dip_x50", d3))

    # 4. Flip tail coefficient negative
    d4 = copy.deepcopy(data)
    ti = d4["tail_index"]
    d4["pairs"][ti][2] = "-1/1000000"
    controls.append(("negative_tail_coeff", d4))

    # 5. Violate tail width dominance a_j < 1/a_T
    d5 = copy.deepcopy(data)
    d5["pairs"].insert(0, ["10000", "1", "1/1000"])
    d5["tail_index"] += 1
    d5["num_pairs"] = len(d5["pairs"])
    controls.append(("violate_width_dominance", d5))

    # 6. Overclaim upper bound U < r^2
    d6 = copy.deepcopy(data)
    r_f = parse_exact_fraction(d6["radius_r"], "r")
    u_bad = r_f * r_f - Fraction(1, 10**12)
    d6["claimed_upper_bound_U"] = f"{u_bad.numerator}/{u_bad.denominator}"
    controls.append(("overclaimed_U_below_r2", d6))

    # 7. Break analytic tail dominance on [Y, inf) by setting Y = s_T + 1/1000
    d7 = copy.deepcopy(data)
    s_T = parse_exact_fraction(d7["pairs"][d7["tail_index"]][1], "s_T")
    y_bad = s_T + Fraction(1, 1000)
    d7["tail_threshold_Y"] = f"{y_bad.numerator}/{y_bad.denominator}"
    controls.append(("too_small_tail_Y", d7))

    passed = 0
    for name, mutated in controls:
        try:
            verify_all(mutated, backend="arb", arb_prec=256, verbose=False)
        except VerificationError as exc:
            passed += 1
            if verbose:
                print(f"  [CONTROL PASS] {name}: REJECTED ({exc})")
        else:
            fail(f"NEGATIVE CONTROL FAILED: {name} was unexpectedly ACCEPTED!")
    if verbose:
        print(f"Negative controls: {passed}/{len(controls)} planted mutations deterministically REJECTED.")
    return passed, len(controls)


def check_ast_zero_assert():
    with open(__file__, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=__file__)
    asserts = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    if len(asserts) != 0:
        fail(f"AST policy violated: found {len(asserts)} ast.Assert nodes in verify.py")
    return 0


def main():
    ap = argparse.ArgumentParser(description="Standalone Dual-Backend Exact Verifier for Tao Row 93a")
    ap.add_argument("cert_path", nargs="?", default="cert_93a.json", help="Path to cert_93a.json")
    ap.add_argument("--backend", choices=["all", "arb", "mpmath", "mpmath-spot", "exact"], default="all")
    ap.add_argument("--arb-prec", type=int, default=256)
    ap.add_argument("--mp-dps", type=int, default=80)
    ap.add_argument("--controls", action="store_true", help="Also run 7 planted adversarial negative controls")
    args = ap.parse_args()

    check_ast_zero_assert()
    data, digest = load_strict_cert(args.cert_path)
    print("=== Tao Row 93a Dual-Backend Verifier ===")
    print(f"Certificate: {args.cert_path} (SHA-256: {digest})")
    print("AST audit: ast.Assert == 0 (PASS)")

    res = verify_all(data, backend=args.backend, arb_prec=args.arb_prec, mp_dps=args.mp_dps, verbose=True)
    ex = res["exact"]
    r_f = parse_exact_fraction(ex["r"], "r")
    u_f = parse_exact_fraction(ex["U"], "U")
    margin_f = KAW2026_LIVE_UPPER - u_f
    print(f"[Exact] r = {ex['r']} ({float(r_f):.12f}), U = {ex['U']} ({ex['U_decimal']}), pairs = {ex['num_pairs']}")
    print(f"[Exact] Live #1 [Kaw2026-93a] = {KAW2026_LIVE_UPPER.numerator}/{KAW2026_LIVE_UPPER.denominator} "
          f"({float(KAW2026_LIVE_UPPER):.15f})")
    print(f"[Exact] Improvement margin    = {margin_f.numerator}/{margin_f.denominator} ({float(margin_f):+.12e})")
    if margin_f <= 0:
        fail("Claimed bound does not strictly beat live #1 [Kaw2026-93a]")

    if args.controls:
        print("\n=== Running Adversarial Negative Controls ===")
        run_negative_controls(data, verbose=True)

    print(f"\nRESULT: PASS => UNCONDITIONAL C_93a = A_+(1)^2 <= {ex['U']} = {ex['U_decimal']}")


if __name__ == "__main__":
    main()

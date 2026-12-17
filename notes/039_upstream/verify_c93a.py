#!/usr/bin/env python3
"""Unified verifier for C_93a = A_+(1)^2 <= 60695981701005691/200000000000000000.

Verifies the self-Fourier even-Laguerre witness F(x) = (P(t) + D(t)) e^{-pi x^2},
t = 2*pi*x^2, where:
  - P(t) = sum_{k=0}^{8192} c_k L_{2k}^{(-1/2)}(t) is the unmodified SHA-256 pinned
    [BCK2026] witness (`BCK-degree-16384.json`, Apache-2.0), satisfying P(t) >= 0 on
    [tc, inf) by the Lean 4 theorem `NextProof.projected_rational_upper` of [BCK2026];
  - D(t) = sum_{k=0}^{149} g_k L_{2k}^{(-1/2)}(t) is the dyadic-rational correction
    in `cert_c93a_k150_t0_960.json`.

Modes (zero `assert` statements; all checks enforced via explicit ValueError under `-O`):
  1. Default (full-domain, requires `python-flint`):
       - Pure Python 3 stdlib exact integer/rational verification: strict JSON parser
         (rejecting duplicate keys, native JSON floats, NaN/Infinity), SHA-256 pinning,
         dyadic mode validation, 30-term Machin proof of PI_LO < pi, exact rational
         t1/(2*PI_LO) <= U < [LaV2026] < [BCK2026], exact F(0) < 0 & F(t1) > 0, and
         pure-integer Descartes shift + Vincent-Collins-Akritas (VCA) proof of
         D(t) > 0 on [960, inf).
       - Independent FLINT complex root isolation (`fmpz_poly.complex_roots`) proving
         D(t) > 0 on [960, inf).
       - Full-domain Arb polynomial Taylor-shift enclosures proving F(t) > 0 across
         the entire compact interval [t1, 960] (explicit monomial tail RK + Taylor shift
         remainder + sub-cell remainder t2 + first-order dyadic bisection).
       - Full adversarial negative controls (strict JSON, tampered BCK SHA-256,
         F(0)>0 scaling, shrunk t1, lowered T0=3 tail dip, leading-coefficient flip,
         overclaimed U, and interior planted dip F - eps inside [3, 40]).
  2. `--stdlib-only` (Python 3 standard library only, zero floating-point arithmetic):
       Runs all exact algebraic, endpoint, Descartes+VCA tail checks and stdlib
       negative controls without importing `python-flint`. Interior positivity on
       (t1, 960) requires the default FLINT/Arb phase.
  3. `--tail-only` (Python 3 standard library only, ~2s):
       Runs fast exact algebraic, Machin pi, and Descartes+VCA tail checks on D(t).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
from fractions import Fraction as Fr
import gc
import hashlib
import json
import math
import multiprocessing as mp
import os
import pathlib
import re
import sys
import tempfile
import time

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

SHA_BCK = "ae71adf610b66f2742021b8abcb7fb0156d79936db44b727eee18fe4891213a8"
TC_BCK = Fr(1906884279970892581, 10**18)
BCK_U = Fr(151745029530798611, 500000000000000000)
LAV_U = Fr(60697561264267627, 200000000000000000)
PI_LO = Fr(314159265358979323846264338327950, 10**32)

_RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[1-9][0-9]*)?$")

ZONE_GRID = [
    Fr(33, 10), Fr(5), Fr(73, 10), Fr(105, 10), Fr(145, 10), Fr(19), Fr(24), Fr(29),
    Fr(345, 10), Fr(405, 10), Fr(47), Fr(54), Fr(615, 10), Fr(70), Fr(79), Fr(88),
    Fr(98), Fr(109), Fr(121), Fr(134), Fr(148), Fr(163), Fr(179), Fr(196), Fr(214),
    Fr(235), Fr(258), Fr(283), Fr(310), Fr(345), Fr(382), Fr(420), Fr(440), Fr(475),
    Fr(510), Fr(545), Fr(580), Fr(615), Fr(650), Fr(685), Fr(720), Fr(760), Fr(800),
    Fr(850), Fr(900), Fr(950), Fr(1000),
]

_SHARED_MONO = None
_SHARED_MONO_PREC = 0


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected: {k!r}")
        out[k] = v
    return out


def _reject_float(token: str) -> None:
    raise ValueError(f"Native JSON float rejected (exact rational string required): {token!r}")


def _reject_constant(token: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def strict_json_loads(raw_text: str) -> object:
    return json.loads(
        raw_text,
        object_pairs_hook=_no_dup_pairs,
        parse_float=_reject_float,
        parse_constant=_reject_constant,
    )


def parse_exact_fraction(val: object, field: str) -> Fr:
    require(isinstance(val, str), f"{field}: expected exact rational string, got {type(val).__name__}")
    require(_RAT_RE.match(val) is not None, f"{field}: malformed rational string {val!r}")
    return Fr(val)


def format_frac_outward(val: Fr, digits: int = 18) -> tuple[str, str]:
    """Return strictly downward- and upward-rounded decimal strings [lo, hi] enclosing val."""
    scale = 10**digits
    lo_scaled = (val.numerator * scale) // val.denominator
    hi_scaled = -((-val.numerator * scale) // val.denominator)

    def _fmt(n: int) -> str:
        neg = n < 0
        an = -n if neg else n
        ip, fp = divmod(an, scale)
        return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"

    return _fmt(lo_scaled), _fmt(hi_scaled)


def format_frac_sci_outward(val: Fr, sig: int = 8) -> tuple[str, str]:
    """Format exact rational val into outward-rounded scientific strings without float()."""
    if val == 0:
        z = "0." + "0" * (sig - 1) + "e+00"
        return z, z
    aval = -val if val < 0 else val
    e = ((aval.numerator.bit_length() - aval.denominator.bit_length()) * 30103) // 100000
    pow10 = Fr(10**e, 1) if e >= 0 else Fr(1, 10 ** (-e))
    while aval < pow10:
        e -= 1
        pow10 /= 10
    while aval >= pow10 * 10:
        e += 1
        pow10 *= 10
    lo_s, hi_s = format_frac_outward(val / pow10, sig - 1)
    exp_s = f"e{e:+03d}"
    return lo_s + exp_s, hi_s + exp_s


def prove_machin_pi_bounds(terms: int = 30) -> tuple[Fr, Fr]:
    """Exact rational enclosure pi_lo < pi < pi_hi via Machin's identity."""
    require(terms >= 4 and terms % 2 == 0, "Machin terms must be an even integer >= 4")

    def _atan_bounds(inv_x: int, m_even: int) -> tuple[Fr, Fr]:
        s = Fr(0)
        x2 = inv_x * inv_x
        dp = inv_x
        for k in range(m_even):
            term = Fr(1, (2 * k + 1) * dp)
            s = s + term if (k % 2 == 0) else s - term
            dp *= x2
        return s, s + Fr(1, (2 * m_even + 1) * dp)

    a5_lo, a5_hi = _atan_bounds(5, terms)
    a239_lo, a239_hi = _atan_bounds(239, terms)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    require(pi_lo < pi_hi, "Machin pi enclosure inverted")
    return pi_lo, pi_hi


def _laguerre_monomials(n: int) -> list[Fr]:
    out = []
    fac = 1
    for j in range(n + 1):
        if j >= 2:
            fac *= j
        b = Fr(1)
        for i in range(1, n - j + 1):
            b *= Fr(2 * j - 1 + 2 * i, 2 * i)
        out.append(((-1) ** j) * b / fac)
    return out


def exact_D_integer_poly(g_fracs: list[Fr]) -> tuple[list[Fr], list[int]]:
    """Return rational monomial vector Q and primitive integer polynomial Z in Z[t] for D(t)."""
    Q = [Fr(0)] * (2 * len(g_fracs) - 1)
    for k, gk in enumerate(g_fracs):
        if gk:
            for j, cj in enumerate(_laguerre_monomials(2 * k)):
                Q[j] += gk * cj
    while Q and Q[-1] == 0:
        Q.pop()
    require(len(Q) >= 2, "D(t) degree must be >= 1")
    lcm_den = 1
    for q in Q:
        lcm_den = lcm_den // math.gcd(lcm_den, q.denominator) * q.denominator
    Z = [int(q * lcm_den) for q in Q]
    g_all = 0
    for c in Z:
        g_all = math.gcd(g_all, abs(c))
    if g_all > 1:
        Z = [c // g_all for c in Z]
    return Q, Z


def shift_int_poly(Z: list[int], s: int) -> list[int]:
    """Compute exact integer coefficients of Z(s + y) via synthetic division."""
    a = list(Z)
    n = len(a) - 1
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            a[j] += s * a[j + 1]
    return a


def mobius_vca_coeffs(Z: list[int], a: Fr, b: Fr) -> list[int]:
    """Exact integer coefficients of (1 + y)^d * Z((a + b*y) / (1 + y)), strictly > 0 on (a, b) if all >= 0."""
    d = len(Z) - 1
    lcm_den = 1
    for x in (a, b):
        lcm_den = lcm_den // math.gcd(lcm_den, x.denominator) * x.denominator
    an = int(a * lcm_den)
    bn = int(b * lcm_den)
    # Build powers (an + bn*y)^j * (lcm_den + lcm_den*y)^(d - j) in pure integer arithmetic
    pow_ab = [[1]]
    for _ in range(d):
        prev = pow_ab[-1]
        nxt = [0] * (len(prev) + 1)
        for i, v in enumerate(prev):
            nxt[i] += v * an
            nxt[i + 1] += v * bn
        pow_ab.append(nxt)
    pow_1y = [[1]]
    for _ in range(d):
        prev = pow_1y[-1]
        nxt = [0] * (len(prev) + 1)
        for i, v in enumerate(prev):
            nxt[i] += v * lcm_den
            nxt[i + 1] += v * lcm_den
        pow_1y.append(nxt)
    out = [0] * (d + 1)
    for j, zj in enumerate(Z):
        if zj == 0:
            continue
        p1 = pow_ab[j]
        p2 = pow_1y[d - j]
        for i1, v1 in enumerate(p1):
            c1 = zj * v1
            for i2, v2 in enumerate(p2):
                out[i1 + i2] += c1 * v2
    return out


def eval_int_poly(Z: list[int], x: Fr) -> Fr:
    acc = Fr(0)
    for c in reversed(Z):
        acc = acc * x + c
    return acc


def vca_positive_interval(Z: list[int], a: Fr, b: Fr, depth: int = 0, max_depth: int = 32) -> int:
    """Pure-integer Vincent-Collins-Akritas proof that Z(t) > 0 for all t in [a, b]."""
    require(eval_int_poly(Z, a) > 0 and eval_int_poly(Z, b) > 0, f"E_VCA_ENDPOINT: Z <= 0 at [{a}, {b}]")
    mc = mobius_vca_coeffs(Z, a, b)
    if all(c >= 0 for c in mc) and any(c > 0 for c in mc):
        return 1
    require(depth < max_depth, f"E_VCA_DEPTH: failed to certify Z > 0 on [{a}, {b}]")
    mid = (a + b) / 2
    return (
        vca_positive_interval(Z, a, mid, depth + 1, max_depth)
        + vca_positive_interval(Z, mid, b, depth + 1, max_depth)
    )


def verify_D_tail_exact_int(g_fracs: list[Fr], T0: int) -> dict[str, int]:
    """Exact pure-integer Descartes + VCA proof that D(t) > 0 for ALL t >= T0."""
    _, Z = exact_D_integer_poly(g_fracs)
    require(Z[-1] > 0, f"E_D_LEAD_NONPOS: lead={Z[-1]}")
    B = None
    for cand_B in (T0, T0 + 100, T0 + 240, T0 + 500, T0 + 1000, T0 + 2000):
        R = shift_int_poly(Z, cand_B)
        if R[0] > 0 and all(c >= 0 for c in R):
            B = cand_B
            break
    require(B is not None, "E_NO_DESCARTES_SHIFT_BOUND")
    n_cells = 0 if B == T0 else vca_positive_interval(Z, Fr(T0), Fr(B))
    return {"deg": len(Z) - 1, "T0": T0, "descartes_all_pos_B": int(B), "exact_vca_cells_on_T0_B": n_cells}


def eval_F0_exact(W_even: list[Fr]) -> Fr:
    L0 = Fr(1)
    acc = W_even[0]
    for k in range(1, len(W_even)):
        L0 = L0 * Fr((4 * k - 3) * (4 * k - 1), (4 * k) * (4 * k - 2))
        acc += W_even[k] * L0
    return acc


def eval_F_exact_int(W_even: list[Fr], t: Fr) -> Fr:
    """Exact sum_k W_even[k] * L_{2k}^{(-1/2)}(t) via denominator-free integer recurrence."""
    p, q = t.numerator, t.denominator
    D = 1
    for x in W_even:
        if x:
            D = D // math.gcd(D, x.denominator) * x.denominator
    w_full = [0] * (2 * len(W_even) - 1)
    for k, x in enumerate(W_even):
        if x:
            w_full[2 * k] = x.numerator * (D // x.denominator)
    N = len(w_full) - 1
    prev, cur = 0, 1
    tot = w_full[0]
    for n in range(N):
        prev, cur = cur, (q * (4 * n + 1) - 2 * p) * cur - q * q * n * (4 * n - 2) * prev
        tot = tot * (2 * q * (n + 1)) + w_full[n + 1] * cur
    return Fr(tot, D * ((2 * q) ** N) * math.factorial(N))


def combine_even_weights(c_bck: list[Fr], g_modes: list[Fr]) -> list[Fr]:
    W = [Fr(0)] * (2 * len(c_bck) - 1)
    for k, v in enumerate(c_bck):
        W[2 * k] += v
    for k, v in enumerate(g_modes):
        W[2 * k] += v
    return W


def parse_and_validate_cert(cert_obj: object) -> tuple[Fr, list[Fr], int, Fr, Fr]:
    require(isinstance(cert_obj, dict), "Certificate root must be a JSON object")
    req = {"base_witness", "base_witness_sha256", "base_cutoff_tc", "g_modes", "zone_end_T0", "new_cutoff_t1", "claimed_U"}
    missing = req - set(cert_obj.keys())
    require(not missing, f"Certificate missing required keys: {sorted(missing)}")
    require(cert_obj["base_witness"] == "BCK-degree-16384.json", "Unexpected base_witness filename")
    require(cert_obj["base_witness_sha256"] == SHA_BCK, "base_witness_sha256 mismatch vs [BCK2026]")

    tc = parse_exact_fraction(cert_obj["base_cutoff_tc"], "base_cutoff_tc")
    require(tc == TC_BCK, "E_TC_MISMATCH: base_cutoff_tc does not match [BCK2026] Lean cutoff")

    raw_g = cert_obj["g_modes"]
    require(isinstance(raw_g, list) and 0 < len(raw_g) <= 256, "g_modes must be a list of length 1..256")
    g_fracs = [parse_exact_fraction(s, f"g_modes[{i}]") for i, s in enumerate(raw_g)]
    require(
        all(x.denominator > 0 and (x.denominator & (x.denominator - 1)) == 0 for x in g_fracs),
        "E_NOT_DYADIC: all g_modes must have power-of-2 denominators",
    )

    T0_frac = parse_exact_fraction(cert_obj["zone_end_T0"], "zone_end_T0")
    require(T0_frac.denominator == 1, "E_T0_NOT_INTEGER: zone_end_T0 must be an exact integer")
    T0 = int(T0_frac.numerator)

    t1 = parse_exact_fraction(cert_obj["new_cutoff_t1"], "new_cutoff_t1")
    U = parse_exact_fraction(cert_obj["claimed_U"], "claimed_U")
    require(tc <= T0 <= 2000 and 0 < t1 < tc, "E_RANGE: require 0 < t1 < tc <= T0 <= 2000")

    pi_lo_proved, _ = prove_machin_pi_bounds(30)
    require(PI_LO < pi_lo_proved, "E_PI_LO_UNPROVED")
    require(t1 / (2 * PI_LO) <= U, "E_U_UNDERCLAIMED: U < t1 / (2 * PI_LO)")
    require(U < LAV_U and U < BCK_U, "E_U_NOT_IMPROVING_SOTA")
    return tc, g_fracs, T0, t1, U


def load_bck_coefficients(bck_bytes: bytes) -> list[Fr]:
    digest = hashlib.sha256(bck_bytes).hexdigest()
    require(digest == SHA_BCK, f"E_BCK_SHA: expected {SHA_BCK}, got {digest}")
    bck_obj = strict_json_loads(bck_bytes.decode("utf-8"))
    require(isinstance(bck_obj, dict), "BCK witness must be a JSON object")
    require(bck_obj.get("schema") == "even-laguerre-alpha-minus-half-v1", "Unexpected BCK schema")
    raw_c = bck_obj.get("coefficients")
    require(isinstance(raw_c, list) and len(raw_c) == 8193, "BCK witness must contain 8193 even-Laguerre coefficients")
    return [parse_exact_fraction(s, f"bck.coefficients[{i}]") for i, s in enumerate(raw_c)]


# ---------------- Optional FLINT/Arb Full-Domain Phase ----------------

def verify_D_tail_flint(g_modes: list[Fr], T0: int) -> dict[str, int]:
    """Independent FLINT exact integer polynomial root isolation certifying D(t) > 0 on [T0, inf)."""
    import flint

    Q, Z_int = exact_D_integer_poly(g_modes)
    require(Q[-1] > 0, "D(t) leading coefficient must be positive")
    require(eval_int_poly(Z_int, Fr(T0)) > 0, f"D(T0) <= 0 at T0={T0}")
    Z = flint.fmpz_poly(Z_int)
    flint.ctx.prec = 256
    roots = Z.complex_roots()
    T0_arb = flint.arb(T0)
    n_total = 0
    n_real_ge_T0 = 0
    for root_ball, mult in roots:
        n_total += mult
        if root_ball.imag.contains(0) and not (root_ball.real < T0_arb):
            n_real_ge_T0 += mult
    require(n_total == len(Q) - 1, f"Incomplete root isolation: {n_total} != {len(Q) - 1}")
    require(n_real_ge_T0 == 0, f"Found {n_real_ge_T0} real root(s) >= T0={T0}")
    return {"deg": len(Q) - 1, "isolated_roots": n_total, "real_roots_ge_T0": 0}


def _to_arb(x: Fr):
    from flint import arb
    return arb(x.numerator) / x.denominator


def _blocked_poly_mul_trunc(a_coeffs: list, b_coeffs: list, length: int, block: int = 4096) -> list:
    from flint import arb, arb_poly

    out = [arb(0)] * length
    B = arb_poly(b_coeffs[:length])
    for start in range(0, min(len(a_coeffs), length), block):
        prod = (arb_poly(a_coeffs[start : start + block]) * B).coeffs()
        limit = min(len(prod), length - start)
        for k in range(limit):
            out[start + k] += prod[k]
    return out


def laguerre_to_monomial_arb(W_full: list[Fr], prec_bits: int):
    import flint
    from flint import arb, arb_poly

    flint.ctx.prec = prec_bits
    N = len(W_full) - 1
    G = [arb(1)]
    for n in range(1, N + 1):
        G.append(G[-1] * arb(2 * n - 1) / 2)
    fac = [arb(1)]
    for k in range(1, N + 1):
        fac.append(fac[-1] * k)
    rev = [_to_arb(W_full[n]) * G[n] for n in range(N, -1, -1)]
    inv_fac = [arb(1) / f for f in fac]
    conv = _blocked_poly_mul_trunc(rev, inv_fac, N + 1)
    coeffs = [((-1) ** j) * conv[N - j] / (G[j] * fac[j]) for j in range(N + 1)]
    return arb_poly(coeffs)


def _required_bits(deg: int, hi: Fr) -> int:
    return int(2.0 * math.log2(math.e) * math.sqrt(deg * float(hi))) + 160


def _certify_interval_group(args) -> tuple[bool, str | None, int, float | None, int]:
    W_full, intervals, J_base, nsub, J2 = args
    import flint
    from flint import arb, arb_poly

    h_max = max(hi for _, hi in intervals)
    prec = _required_bits(len(W_full) - 1, h_max)
    F_mono = _SHARED_MONO if (_SHARED_MONO is not None and _SHARED_MONO_PREC >= prec) else laguerre_to_monomial_arb(W_full, prec)

    flint.ctx.prec = prec
    NF = F_mono.degree()
    m_all = F_mono.coeffs()
    fac = [arb(1)]
    for k in range(1, NF + 1):
        fac.append(fac[-1] * k)

    subchecks = 0
    min_scaled_lb = None
    for lo, hi in intervals:
        flint.ctx.prec = prec
        c = (lo + hi) / 2
        h = (hi - lo) / 2
        J = J_base if hi <= 310 else max(J_base, 440)

        ahi = _to_arb(hi)
        thresh = arb(2) ** (-700)
        K = NF
        RK = arb(0)
        pw_hi = ahi**NF
        while K > J + 1:
            term_bd = abs(m_all[K]) * pw_hi
            if not (term_bd < thresh):
                break
            RK += term_bd
            pw_hi = pw_hi / ahi
            K -= 1

        c_arb = _to_arb(c)
        pw_c = [arb(1)]
        for k in range(1, K + 1):
            pw_c.append(pw_c[-1] * c_arb)
        rev_m = [m_all[n] * fac[n] for n in range(K, -1, -1)]
        c_div_fac = [pw_c[k] / fac[k] for k in range(K + 1)]
        conv = _blocked_poly_mul_trunc(rev_m, c_div_fac, K + 1)
        q = [conv[K - j] / fac[j] for j in range(K + 1)]

        h_arb = _to_arb(h)
        pw_h = h_arb ** (J + 1)
        tail_shift = RK + arb(0)
        for j in range(J + 1, K + 1):
            tail_shift += abs(q[j]) * pw_h
            pw_h = pw_h * h_arb

        flint.ctx.prec = 320 if hi <= 310 else 520
        T_local = arb_poly([x + arb(0) for x in q[: J + 1]])
        w = (hi - lo) / nsub
        w_arb = _to_arb(w)

        for idx in range(nsub):
            x0 = -h + w * idx
            e_coeffs = T_local(arb_poly([_to_arb(x0), arb(1)])).coeffs()
            if e_coeffs[0] + tail_shift < 0:
                return (False, f"certified F < 0 near t={c + x0}", subchecks, None, prec)

            t2 = arb(0)
            pw_w = w_arb ** (J2 + 1)
            for j in range(J2 + 1, len(e_coeffs)):
                t2 += abs(e_coeffs[j]) * pw_w
                pw_w = pw_w * w_arb
            T_sub = arb_poly(e_coeffs[: J2 + 1])
            err_tot = tail_shift + t2

            stack = [(Fr(0), w)]
            while stack:
                u0, r = stack.pop()
                subchecks += 1
                if subchecks > 250000 or r < Fr(1, 10**8):
                    return (False, f"bisection budget exceeded near t={c + x0 + u0}", subchecks, None, prec)
                f_c = T_sub(arb_poly([_to_arb(u0), arb(1)])).coeffs() if u0 else T_sub.coeffs()
                if f_c[0] + err_tot < 0:
                    return (False, f"certified F < 0 near t={c + x0 + u0}", subchecks, None, prec)

                r_arb = _to_arb(r)
                quad_bd = arb(0)
                pw_r = arb(1)
                for k in range(2, len(f_c)):
                    pw_r = pw_r * r_arb
                    quad_bd += abs(f_c[k]) * pw_r
                lb = f_c[0] - err_tot + r_arb * arb.min(arb(0), f_c[1] - quad_bd)
                if lb > 0:
                    scaled = lb / (_to_arb(c + x0 + u0 + r) / 2).exp()
                    min_scaled_lb = scaled if min_scaled_lb is None else arb.min(min_scaled_lb, scaled)
                    continue
                half = r / 2
                stack.append((u0, half))
                stack.append((u0 + half, half))

    lb_val = float(min_scaled_lb.lower()) if min_scaled_lb is not None else None
    return (True, None, subchecks, lb_val, prec)


def verify_compact_zone_arb(
    W_full: list[Fr], lo: Fr, hi: Fr, workers: int = 2, J: int = 320, nsub: int = 48, J2: int = 40
) -> dict[str, object]:
    """Certify F(t) > 0 on the entire contiguous interval [lo, hi] via Arb Taylor-shift balls."""
    global _SHARED_MONO, _SHARED_MONO_PREC

    t0 = time.perf_counter()
    pts = [lo] + [b for b in ZONE_GRID if lo < b < hi] + [hi]
    intervals = list(zip(pts[:-1], pts[1:]))
    require(bool(intervals) and intervals[0][0] == lo and intervals[-1][1] == hi, "Interval partition error")
    for (_, b_prev), (a_next, _) in zip(intervals, intervals[1:]):
        require(b_prev == a_next, "Non-contiguous interval partition")

    deg = len(W_full) - 1
    top_prec = _required_bits(deg, hi)
    eff_workers = max(1, workers)
    if top_prec > 7000:
        eff_workers = min(eff_workers, 2)
    elif top_prec > 4200:
        eff_workers = min(eff_workers, 3)

    use_fork = eff_workers > 1 and ("fork" in mp.get_all_start_methods())
    if not use_fork:
        eff_workers = 1

    groups: list[list[tuple[Fr, Fr]]] = [[] for _ in range(eff_workers)]
    loads = [0.0] * eff_workers
    for iv in sorted(intervals, key=lambda pair: -pair[1]):
        best_i = min(
            range(eff_workers),
            key=lambda i: loads[i] + (_required_bits(deg, groups[i][0][1]) if groups[i] else _required_bits(deg, iv[1])) ** 1.6,
        )
        ref_hi = groups[best_i][0][1] if groups[best_i] else iv[1]
        loads[best_i] += float(_required_bits(deg, ref_hi)) ** 1.6
        groups[best_i].append(iv)
    for gr in groups:
        gr.sort(key=lambda pair: pair[0])

    jobs = [(W_full, gr, J, nsub, J2) for gr in groups if gr]
    _SHARED_MONO = laguerre_to_monomial_arb(W_full, top_prec)
    _SHARED_MONO_PREC = top_prec
    gc.collect()

    results = []
    if use_fork and len(jobs) > 1:
        ex = ProcessPoolExecutor(max_workers=len(jobs), mp_context=mp.get_context("fork"))
        try:
            futs = [ex.submit(_certify_interval_group, jb) for jb in jobs]
            for fu in as_completed(futs):
                res = fu.result()
                results.append(res)
                if not res[0]:
                    break
        finally:
            for p in list(getattr(ex, "_processes", {}).values()):
                p.terminate()
            ex.shutdown(wait=False, cancel_futures=True)
    else:
        for jb in jobs:
            res = _certify_interval_group(jb)
            results.append(res)
            if not res[0]:
                break

    _SHARED_MONO = None
    _SHARED_MONO_PREC = 0

    for ok, err_msg, _, _, _ in results:
        require(ok, f"Compact-zone Arb check failed: {err_msg}")
    require(len(results) == len(jobs), "Not all compact-zone worker groups completed")

    min_lb = min((r[3] for r in results if r[3] is not None), default=float("nan"))
    return {
        "intervals": len(intervals),
        "subchecks": sum(r[2] for r in results),
        "max_prec_bits": max(r[4] for r in results),
        "min_scaled_lb": min_lb,
        "dt_s": round(time.perf_counter() - t0, 2),
    }


def _find_arb_dip_t(W_full: list[Fr], lo_num: int = 7, hi_num: int = 80, denom: int = 2) -> Fr:
    from flint import arb, ctx

    old_prec = ctx.prec
    try:
        ctx.prec = 256
        wa = [arb(x.numerator) / arb(x.denominator) for x in W_full]
        N = len(wa) - 1
        best_t = Fr(lo_num, denom)
        best_v = None
        for num in range(lo_num, hi_num + 1):
            t = arb(num) / arb(denom)
            prev, cur, acc = arb(0), arb(1), wa[0]
            for n in range(N):
                nxt = ((arb(4 * n + 1) / arb(2) - t) * cur - (arb(2 * n - 1) / arb(2)) * prev) / arb(n + 1)
                prev, cur = cur, nxt
                if wa[n + 1] != 0:
                    acc += wa[n + 1] * cur
            v_mid = float(acc.mid())
            if best_v is None or v_mid < best_v:
                best_v = v_mid
                best_t = Fr(num, denom)
        return best_t
    finally:
        ctx.prec = old_prec


def run_negative_controls(
    cert_obj: dict[str, object],
    g_fracs: list[Fr],
    T0: int,
    t1: Fr,
    U: Fr,
    bck_bytes: bytes | None,
    c_bck: list[Fr] | None,
    run_arb_nc: bool,
    workers: int,
) -> None:
    def _expect_reject(label: str, fn) -> None:
        rejected = False
        try:
            fn()
        except ValueError:
            rejected = True
        require(rejected, f"NEGATIVE CONTROL FAILED (accepted): {label}")
        print(f"  [NC PASS] {label} -> REJECTED", flush=True)

    _expect_reject("NC1a duplicate JSON key", lambda: strict_json_loads('{"a":"1","a":"2"}'))
    _expect_reject("NC1b native JSON float", lambda: strict_json_loads('{"a":0.5}'))
    _expect_reject("NC1c JSON NaN constant", lambda: strict_json_loads('{"a":NaN}'))
    _expect_reject("NC2 lowered T0=3 tail dip (Descartes/VCA)", lambda: verify_D_tail_exact_int(g_fracs, 3))
    g_flip = list(g_fracs)
    g_flip[-1] = -g_flip[-1]
    _expect_reject("NC3 leading coefficient sign flip", lambda: verify_D_tail_exact_int(g_flip, T0))
    bad_u = copy.deepcopy(cert_obj)
    bad_u["claimed_U"] = str(U - Fr(1, 10**12))
    _expect_reject("NC4 overclaimed U < t1/(2*PI_LO)", lambda: parse_and_validate_cert(bad_u))

    if bck_bytes is not None and c_bck is not None:
        _expect_reject("NC5 tampered BCK-degree-16384.json SHA-256", lambda: load_bck_coefficients(bck_bytes + b" "))
        W_scaled = list(c_bck)
        for k, gk in enumerate(g_fracs):
            W_scaled[k] += gk * Fr(17, 16)
        _expect_reject("NC6a scaled g*(17/16) gives F(0) > 0", lambda: require(eval_F0_exact(W_scaled) < 0, "F(0)>=0"))

        W_even = list(c_bck)
        for k, gk in enumerate(g_fracs):
            W_even[k] += gk
        _expect_reject(
            "NC6b shrunk t1 - 1e-6 gives F(t1_bad) < 0",
            lambda: require(eval_F_exact_int(W_even, t1 - Fr(1, 10**6)) > 0, "F(t1)<=0"),
        )

        if run_arb_nc:
            _expect_reject("NC7 lowered T0=3 tail dip (FLINT roots)", lambda: verify_D_tail_flint(g_fracs, 3))
            W_full = combine_even_weights(c_bck, g_fracs)
            t_star = _find_arb_dip_t(W_full, 7, min(80, T0 * 2 - 4), 2)
            F_star = eval_F_exact_int(W_even, t_star)
            require(F_star > 0, "Expected F(t*) > 0 for valid certificate")
            eps = F_star * Fr(1001, 1000)
            W_bad_even = list(W_even)
            W_bad_even[0] -= eps
            W_bad_full = list(W_full)
            W_bad_full[0] -= eps
            require(eval_F_exact_int(W_bad_even, t_star) < 0, "NC8 setup failed: F_bad(t*) not negative")
            hi_win = min(Fr(T0), Fr(math.ceil(float(t_star)) + 3))
            while hi_win < T0 and eval_F_exact_int(W_bad_even, hi_win) <= 0:
                hi_win = min(Fr(T0), hi_win + Fr(5))
            lo_win = Fr(3)
            require(
                eval_F_exact_int(W_bad_even, lo_win) > 0 and eval_F_exact_int(W_bad_even, hi_win) > 0,
                "NC8 setup failed: endpoints not positive",
            )
            _expect_reject(
                f"NC8 interior planted dip at t*={t_star} inside [{lo_win}, {hi_win}] (endpoints > 0; Arb catches)",
                lambda: verify_compact_zone_arb(W_bad_full, lo_win, hi_win, workers=workers),
            )


def main() -> int:
    here = pathlib.Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="Unified exact + FLINT/Arb verifier for C_93a.")
    ap.add_argument("cert", nargs="?", default=str(here / "cert_c93a_k150_t0_960.json"))
    ap.add_argument("--bck", default=str(here / "BCK-degree-16384.json"))
    ap.add_argument("--stdlib-only", action="store_true", help="Run exact stdlib phase only (no python-flint)")
    ap.add_argument("--tail-only", action="store_true", help="Run fast exact algebraic/tail check only")
    ap.add_argument("--workers", type=int, default=2, help="Fork workers for Arb compact zone on POSIX")
    ap.add_argument("--no-controls", action="store_true", help="Skip adversarial negative controls")
    args = ap.parse_args()

    t_start = time.perf_counter()
    cert_path = pathlib.Path(args.cert)
    cert_bytes = cert_path.read_bytes()
    cert_sha = hashlib.sha256(cert_bytes).hexdigest()
    cert_obj = strict_json_loads(cert_bytes.decode("utf-8"))
    tc, g_fracs, T0, t1, U = parse_and_validate_cert(cert_obj)

    u_lo, u_hi = format_frac_outward(U, 18)
    ratio_lo, ratio_hi = format_frac_outward(t1 / (2 * PI_LO), 21)
    diff_lav_lo, diff_lav_hi = format_frac_sci_outward(LAV_U - U, 6)
    diff_bck_lo, diff_bck_hi = format_frac_sci_outward(BCK_U - U, 6)

    print(f"=== C_93a Unified Verifier ({cert_path.name}) ===", flush=True)
    print(f"  cert SHA-256:    {cert_sha}", flush=True)
    print(f"  parameters:      K={len(g_fracs)} dyadic even-Laguerre modes, T0={T0}, t1={t1}, tc={tc}", flush=True)
    print(f"  Machin pi check: PI_LO = {PI_LO} < pi (30-term Machin exact Fraction enclosure)", flush=True)
    print(f"  bound check:     t1/(2*PI_LO) in [{ratio_lo}, {ratio_hi}] <= U = {U} in [{u_lo}, {u_hi}]", flush=True)
    print(f"  improvement:     below [LaV2026] by [{diff_lav_lo}, {diff_lav_hi}]; below [BCK2026] by [{diff_bck_lo}, {diff_bck_hi}]", flush=True)

    tail_t0 = time.perf_counter()
    tail_info = verify_D_tail_exact_int(g_fracs, T0)
    tail_dt = time.perf_counter() - tail_t0
    print(
        f"  [CHECK 1 EXACT INTEGER TAIL D > 0 ON [{T0}, inf)] PASS "
        f"(deg={tail_info['deg']}, Descartes B={tail_info['descartes_all_pos_B']}, "
        f"VCA cells={tail_info['exact_vca_cells_on_T0_B']}, {tail_dt:.2f}s)",
        flush=True,
    )

    bck_bytes = None
    c_bck = None
    W_even = None
    if not args.tail_only:
        bck_bytes = pathlib.Path(args.bck).read_bytes()
        c_bck = load_bck_coefficients(bck_bytes)
        W_even = list(c_bck)
        for k, gk in enumerate(g_fracs):
            W_even[k] += gk

        F0 = eval_F0_exact(W_even)
        if not (F0 < 0):
            raise ValueError("E_Q0_NONNEG: exact Q(0) = F(0) >= 0")
        f0_lo, f0_hi = format_frac_sci_outward(F0, 8)
        print(f"  [CHECK 2 EXACT Q(0) = F(0) < 0] PASS (Q(0) in [{f0_lo}, {f0_hi}])", flush=True)

        t_ft1 = time.perf_counter()
        Qt1 = eval_F_exact_int(W_even, t1)
        if not (Qt1 > 0):
            raise ValueError("E_QT1_NONPOS: exact Q(t1) <= 0")
        qt1_lo, qt1_hi = format_frac_sci_outward(Qt1, 8)
        print(
            f"  [CHECK 3 EXACT Q(t1) > 0 (=> F(r1) = exp(-t1/2)*Q(t1) > 0)] PASS "
            f"(Q(t1) in [{qt1_lo}, {qt1_hi}], {time.perf_counter() - t_ft1:.2f}s)",
            flush=True,
        )

    run_arb = (not args.tail_only) and (not args.stdlib_only)
    if run_arb:
        flint_tail = verify_D_tail_flint(g_fracs, T0)
        print(f"  [CHECK 4 FLINT ROOT ISOLATION D > 0 ON [{T0}, inf)] PASS ({flint_tail})", flush=True)
        W_full = combine_even_weights(c_bck, g_fracs)
        zone_res = verify_compact_zone_arb(W_full, t1, Fr(T0), workers=args.workers)
        print(
            f"  [CHECK 5 ARB COMPACT ZONE Q(t) > 0 ON [{t1}, {T0}]] PASS "
            f"(intervals={zone_res['intervals']}, subchecks={zone_res['subchecks']}, "
            f"max_prec={zone_res['max_prec_bits']}b, min_lb={zone_res['min_scaled_lb']:.3e}, {zone_res['dt_s']}s)",
            flush=True,
        )

    if not args.no_controls:
        run_negative_controls(cert_obj, g_fracs, T0, t1, U, bck_bytes, c_bck, run_arb, args.workers)

    dt = time.perf_counter() - t_start
    if args.tail_only:
        mode = "STDLIB TAIL-ONLY"
    elif args.stdlib_only:
        mode = "STDLIB EXACT ALGEBRAIC/ENDPOINT/TAIL"
        print(
            f"  [SCOPE NOTE] Certified exact Q(0)=F(0)<0, Q(t1)>0 (=> F(r1)>0), D>0 on [{T0}, inf), and U >= t1/(2*pi). "
            f"Run without --stdlib-only (with python-flint) to certify compact interior positivity Q(t)>0 on (t1, {T0}).",
            flush=True,
        )
    else:
        mode = "FULL-DOMAIN EXACT + FLINT/ARB"
    print(f"OVERALL ({mode}): PASS ({dt:.2f}s)", flush=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except ValueError as exc:
        print(f"VERIFICATION FAILED: {exc}", file=sys.stderr)
        raise SystemExit(2)

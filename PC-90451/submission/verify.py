#!/usr/bin/env python3
"""Exact rational certification of the counterexample to PC-90451:
"Does the disk maximize the second exterior Robin eigenvalue at fixed perimeter?"

Uses ONLY the Python 3 standard library (`fractions.Fraction`), with zero
floating-point arithmetic in any certification step.

Verifies:
1. Exact rational bounds on pi (via Machin's formula) and cos(x) (via
   alternating Taylor series).
2. Exact rational moment-recurrence bounds on M_1(x)/M_0(x), F(x) = x K_0(x)/K_1(x),
   and K_1(x)/K_0(x).
3. Cross-check of all 6 disk benchmark brackets from the problem proposal
   (including R=1, alpha=-2 and R=2, alpha=-1).
4. Complete certification of the counterexample obstacle
     Omega = {(r cos th, r sin th) : ((r - 1)/delta)^2 + (1 + cos th)/(1 + cos beta) < 1}
   at delta = 1/10000, beta = 1/20, alpha = -19/20:
     - R = P/(2*pi) > R_{0,lo} and alpha < -1/R,
     - inner trace inequality & nonnegativity condition |alpha_in|*(1 - delta) <= 1,
     - outer trace inequality & ground-state lower bound via phi(r) = K_0(kappa_+ r),
     - disk upper bound lambda_2^alpha(E_R) < -k_0^2 via shifted 2D trial space,
     - strict separation lambda_2^alpha(E) >= Lambda_lo > -k_0^2 > lambda_2^alpha(E_R).
5. Negative-control tests confirming the verifier rejects mutated/invalid certificates.
"""

import json
import sys
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Run without -O or -OO so assertions remain active.")

MOMENT_DEPTH = 96


def atan_bounds(q, terms=20):
    """Exact rational bounds lo < arctan(q) < hi for rational 0 < q < 1.

    Uses the alternating Leibniz-Gregory Taylor series:
      arctan(q) = sum_{k=0}^infty (-1)^k q^{2k+1} / (2k+1).
    Partial sum up to even index 2m is strictly above arctan(q);
    partial sum up to odd index 2m+1 is strictly below arctan(q).
    """
    assert isinstance(q, Fraction) and 0 < q < 1
    s = Fraction(0)
    q2 = q * q
    qpow = q
    lo = None
    hi = None
    for k in range(2 * terms):
        term = qpow / (2 * k + 1)
        if k % 2 == 0:
            s += term
            hi = s
        else:
            s -= term
            lo = s
        qpow *= q2
    assert lo < hi
    return lo, hi


def pi_bounds():
    """Exact rational bounds pi_lo < pi < pi_hi via Machin's formula:
      pi = 16 * arctan(1/5) - 4 * arctan(1/239).
    """
    a5_lo, a5_hi = atan_bounds(Fraction(1, 5), terms=12)
    a239_lo, a239_hi = atan_bounds(Fraction(1, 239), terms=6)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    assert Fraction(314159265, 10**8) < pi_lo < pi_hi < Fraction(314159266, 10**8)
    return pi_lo, pi_hi


def cos_bounds(x, pairs=6):
    """Exact rational bounds lo < cos(x) < hi for rational 0 < x < 1.

    Since 0 < x < 1, the alternating Taylor terms x^{2k}/(2k)! strictly decrease
    in magnitude. Stopping at odd k=2m-1 gives a strict lower bound; stopping
    at even k=2m gives a strict upper bound.
    """
    assert isinstance(x, Fraction) and 0 < x < 1
    s = Fraction(1)
    x2 = x * x
    term = Fraction(1)
    lo = None
    hi = s
    for k in range(1, 2 * pairs + 1):
        term = term * x2 / ((2 * k - 1) * (2 * k))
        if k % 2 == 1:
            s -= term
            lo = s
        else:
            s += term
            hi = s
    assert 0 < lo < hi < 1
    return lo, hi


def moment_ratio_bounds(x, depth=MOMENT_DEPTH):
    """Exact rational bounds 0 < r_lo < M_1(x)/M_0(x) < r_hi < 1 for x > 0.

    Here M_n(x) = int_0^infty exp(-2 x t) t^{n-1/2} (1+t)^{-n-1/2} dt satisfies:
      0 < M_{n+1}(x)/M_n(x) < 1,
      (2n+1) M_n - (4n+4+4x) M_{n+1} + (2n+3) M_{n+2} = 0.
    Thus r_n = M_{n+1}/M_n = a_n / (b_n - c_n r_{n+1}) is strictly increasing
    in r_{n+1} on [0, 1] since b_n - c_n = 2n + 1 + 4x > a_n > 0.
    """
    assert isinstance(x, Fraction) and x > 0
    lo, hi = Fraction(0), Fraction(1)
    for n in reversed(range(depth)):
        a = Fraction(2 * n + 1)
        b = Fraction(4 * n + 4) + 4 * x
        c = Fraction(2 * n + 3)
        lo = a / (b - c * lo)
        hi = a / (b - c * hi)
        assert 0 < lo < hi < 1
    return lo, hi


def bessel_F_bounds(x, depth=MOMENT_DEPTH):
    """Exact rational bounds F_lo < x K_0(x)/K_1(x) < F_hi.

    From integration by parts on M_0(x) = exp(x) K_0(x):
      F(x) = x K_0(x)/K_1(x) = 2 x^2 / (2 x + 1 - M_1(x)/M_0(x)).
    """
    r_lo, r_hi = moment_ratio_bounds(x, depth=depth)
    f_lo = (2 * x * x) / (2 * x + 1 - r_lo)
    f_hi = (2 * x * x) / (2 * x + 1 - r_hi)
    assert 0 < f_lo < f_hi
    return f_lo, f_hi


def bessel_K1_over_K0_bounds(x, depth=MOMENT_DEPTH):
    """Exact rational bounds lo < K_1(x)/K_0(x) < hi.

    From the same identity:
      K_1(x)/K_0(x) = (2 x + 1 - M_1(x)/M_0(x)) / (2 x).
    """
    r_lo, r_hi = moment_ratio_bounds(x, depth=depth)
    lo = (2 * x + 1 - r_hi) / (2 * x)
    hi = (2 * x + 1 - r_lo) / (2 * x)
    assert 1 < lo < hi
    return lo, hi


def verify_proposer_disk_brackets():
    """Cross-check all 6 disk benchmark brackets from the problem proposal."""
    benchmarks = [
        ("zero", Fraction(2), Fraction(-1, 2), None, None, None, None),
        ("zero", Fraction(1), Fraction(-3, 4), None, None, None, None),
        ("negative", Fraction(1), Fraction(-5, 4),
         Fraction("0.461986557916"), Fraction("0.461986557917"),
         Fraction("-0.213431579696"), Fraction("-0.213431579695")),
        ("negative", Fraction(1), Fraction(-2),
         Fraction("1.331579218358"), Fraction("1.331579218359"),
         Fraction("-1.773103214766"), Fraction("-1.773103214762")),
        ("negative", Fraction(2), Fraction(-1),
         Fraction("1.331579218358"), Fraction("1.331579218359"),
         Fraction("-0.443275803692"), Fraction("-0.443275803690")),
        ("negative", Fraction(1), Fraction(-5),
         Fraction("4.430300748328"), Fraction("4.430300748329"),
         Fraction("-19.627564720645"), Fraction("-19.627564720635")),
    ]
    for kind, R, alpha, x_lo, x_hi, E_lo, E_hi in benchmarks:
        target = -alpha * R - 1
        if kind == "zero":
            assert target <= 0
        else:
            assert target > 0 and 0 < x_lo < x_hi and E_lo < E_hi < 0
            assert bessel_F_bounds(x_lo)[1] < target
            assert bessel_F_bounds(x_hi)[0] > target
            assert E_lo <= -(x_hi / R) ** 2 and -(x_lo / R) ** 2 <= E_hi
    return len(benchmarks)


def certify_counterexample(
    alpha, beta, delta, tau, eps, eta, L_out, L_in, psi_hi, kappa_plus, k0
):
    """Certify lambda_2^alpha(E) >= Lambda_lo > -k0^2 > lambda_2^alpha(E_R)
    for the explicit real-analytic simply connected obstacle:
      Omega = {(r cos th, r sin th) : ((r - 1)/delta)^2 + (1 + cos th)/(1 + cos beta) < 1}.

    Raises ValueError if any inequality fails.
    Returns a dict of exact certified rational values.
    """
    abs_alpha = -alpha
    if abs_alpha <= 0:
        raise ValueError("alpha must be negative")
    if not (0 < delta < Fraction(1, 4)):
        raise ValueError("delta out of range")
    if not (0 < eps <= beta < 1):
        raise ValueError("eps/beta out of range")
    if not (0 < tau and beta + tau < 1):
        raise ValueError("tau out of range")
    if not (eta > 0 and 0 < L_in < 1 - delta and L_out > 0):
        raise ValueError("auxiliary parameters out of range")

    pi_lo, pi_hi = pi_bounds()
    if not (beta + tau < pi_lo):
        raise ValueError("beta + tau must be < pi")

    # 1. Exact rational bounds on cos(beta) and cos(beta + tau)
    cb_lo, cb_hi = cos_bounds(beta)
    cbt_lo, cbt_hi = cos_bounds(beta + tau)

    # Lower and upper bounds on cos(beta) - cos(beta + tau) > 0
    diff_lo = cb_lo - cbt_hi
    diff_hi = cb_hi - cbt_lo
    if diff_lo <= 0:
        raise ValueError("cos(beta) - cos(beta + tau) not certified positive")

    # Certify psi(beta + tau) = sqrt((cos beta - cos(beta+tau))/(1 + cos beta)) < psi_hi
    # By squaring: psi_hi^2 > diff_hi / (1 + cb_lo)
    if psi_hi <= 0 or psi_hi * psi_hi <= diff_hi / (1 + cb_lo):
        raise ValueError("psi_hi not certified above psi(beta + tau)")
    delta_1_hi = delta * psi_hi
    if not (delta_1_hi <= L_out and delta_1_hi <= L_in):
        raise ValueError("delta_1_hi must not exceed L_out and L_in")

    # Upper bound on (Psi'_max)^2 = 1 / (4 (1 + cos beta)(cos beta - cos(beta + tau)))
    psi_prime_sq_hi = Fraction(1) / (4 * (1 + cb_lo) * diff_lo)

    # Upper bounds on M_out^2 and M_in^2
    M_out_sq_hi = (delta * delta) * psi_prime_sq_hi
    M_in_sq_hi = (delta * delta) * psi_prime_sq_hi / ((1 - delta) * (1 - delta))

    # 2. Trace-transport constants on D_out
    A_out_hi = (1 + M_out_sq_hi / 2) * (1 + eta)
    B_out_body_hi = (1 + delta) * (1 + M_out_sq_hi / 2) * (1 + Fraction(1) / eta) * delta
    B_out_tip_hi = 2 * (eps + tau) * (1 + delta) + 4 * delta_1_hi * L_out / eps
    B_out_hi = B_out_body_hi + B_out_tip_hi
    C_out_hi = 4 * delta_1_hi / (eps * L_out)

    # 3. Trace-transport constants on D_in
    A_in_hi = (1 + M_in_sq_hi / 2) * (1 + eta) / (1 - delta)
    B_in_body_hi = (1 + M_in_sq_hi / 2) * (1 + Fraction(1) / eta) * delta / (1 - delta)
    B_in_tip_hi = 2 * (eps + tau) + 4 * delta_1_hi * L_in / (eps * (1 - L_in))
    B_in_hi = B_in_body_hi + B_in_tip_hi
    C_in_hi = 4 * delta_1_hi / (eps * L_in * (1 - L_in))

    # Check coercivity denominators
    c_grad_out_lo = 1 - abs_alpha * B_out_hi
    c_grad_in_lo = 1 - abs_alpha * B_in_hi
    if c_grad_out_lo <= 0 or c_grad_in_lo <= 0:
        raise ValueError("1 - |alpha|*B not positive")

    # Effective Robin couplings (magnitudes)
    abs_alpha_out_hi = abs_alpha * A_out_hi / c_grad_out_lo
    abs_alpha_in_hi = abs_alpha * A_in_hi / c_grad_in_lo

    # 4. Inner disk condition: |alpha_in| * (1 - delta) <= 1
    inner_cond_hi = abs_alpha_in_hi * (1 - delta)
    if inner_cond_hi > 1:
        raise ValueError("inner nonnegativity condition |alpha_in|*(1-delta) <= 1 failed")
    Lambda_in_lo = -abs_alpha * C_in_hi

    # 5. Outer exterior-disk ground-state condition:
    #    kappa_plus * K_1(kappa_plus * rho_out) / K_0(kappa_plus * rho_out) >= |alpha_out|
    if kappa_plus <= 0:
        raise ValueError("kappa_plus must be positive")
    rho_out = 1 + delta
    ratio_lo, _ = bessel_K1_over_K0_bounds(kappa_plus * rho_out)
    mu_out_lo = kappa_plus * ratio_lo
    if mu_out_lo < abs_alpha_out_hi:
        raise ValueError("kappa_plus does not certify outer ground-state bound")
    Lambda_out_lo = -c_grad_out_lo * (kappa_plus * kappa_plus) - abs_alpha * C_out_hi

    # Overall certified lower bound on lambda_2^alpha(E)
    Lambda_E_lo = min(Lambda_in_lo, Lambda_out_lo)

    # 6. Perimeter lower bound R > R_0 = 2(1 - beta/pi) > R_{0,lo}
    # Since pi_lo < pi, beta/pi_lo > beta/pi, so 2*(1 - beta/pi_lo) < 2*(1 - beta/pi) < R.
    R0_lo = 2 * (1 - beta / pi_lo)
    if R0_lo <= 0:
        raise ValueError("R0_lo not positive")
    target_disk = -alpha * R0_lo - 1
    if target_disk <= 0:
        raise ValueError("alpha < -1/R not certified")

    # 7. Disk upper bound via shifted 2D trial space:
    #    F(k0 * R0_lo) <= -alpha * R0_lo - 1  ==>  lambda_2^alpha(E_R) < -k0^2
    if k0 <= 0:
        raise ValueError("k0 must be positive")
    _, F_k0_hi = bessel_F_bounds(k0 * R0_lo)
    if F_k0_hi > target_disk:
        raise ValueError("k0 not certified below disk second-eigenvalue wavenumber")
    Lambda_disk_hi = -(k0 * k0)

    # 8. Strict separation: lambda_2^alpha(E) >= Lambda_E_lo > Lambda_disk_hi > lambda_2^alpha(E_R)
    gap_lo = Lambda_E_lo - Lambda_disk_hi
    if gap_lo <= 0:
        raise ValueError("no strict separation between lower and upper bounds")

    return {
        "alpha": alpha,
        "beta": beta,
        "delta": delta,
        "pi_lo": pi_lo,
        "pi_hi": pi_hi,
        "M_out_sq_hi": M_out_sq_hi,
        "M_in_sq_hi": M_in_sq_hi,
        "A_out_hi": A_out_hi,
        "B_out_hi": B_out_hi,
        "C_out_hi": C_out_hi,
        "A_in_hi": A_in_hi,
        "B_in_hi": B_in_hi,
        "C_in_hi": C_in_hi,
        "c_grad_out_lo": c_grad_out_lo,
        "c_grad_in_lo": c_grad_in_lo,
        "R0_lo": R0_lo,
        "inner_cond_hi": inner_cond_hi,
        "abs_alpha_out_hi": abs_alpha_out_hi,
        "abs_alpha_in_hi": abs_alpha_in_hi,
        "mu_out_lo": mu_out_lo,
        "F_k0_hi": F_k0_hi,
        "target_disk": target_disk,
        "Lambda_in_lo": Lambda_in_lo,
        "Lambda_out_lo": Lambda_out_lo,
        "Lambda_E_lo": Lambda_E_lo,
        "Lambda_disk_hi": Lambda_disk_hi,
        "gap_lo": gap_lo,
    }


def run_negative_controls(base_params):
    """Verify that invalid / weakened certificates are strictly rejected."""
    controls = [
        ("positive alpha", {**base_params, "alpha": Fraction(19, 20)}, "alpha must be negative"),
        ("inner cond violated (alpha=-1)", {**base_params, "alpha": Fraction(-1)},
         "inner nonnegativity condition |alpha_in|*(1-delta) <= 1 failed"),
        ("psi_hi too small", {**base_params, "psi_hi": Fraction(1, 200)},
         "psi_hi not certified above psi(beta + tau)"),
        ("kappa_plus too small", {**base_params, "kappa_plus": Fraction(50, 100)},
         "kappa_plus does not certify outer ground-state bound"),
        ("k0 too large", {**base_params, "k0": Fraction(70, 100)},
         "k0 not certified below disk second-eigenvalue wavenumber"),
        ("gap collapsed (k0 too small)", {**base_params, "k0": Fraction(50, 100)},
         "no strict separation between lower and upper bounds"),
    ]
    for label, params, expected_msg in controls:
        try:
            certify_counterexample(**params)
        except ValueError as exc:
            if str(exc) != expected_msg:
                raise AssertionError(f"Control {label!r}: got {str(exc)!r}, expected {expected_msg!r}")
            print(f"REJECT [control] {label}: {exc}")
        else:
            raise AssertionError(f"Control {label!r} was unexpectedly accepted!")
    return len(controls)


def _format_scaled_int(n, digits):
    sign = "-" if n < 0 else ""
    an = abs(n)
    scale = 10 ** digits
    whole, frac = divmod(an, scale)
    return f"{sign}{whole}.{frac:0{digits}d}"


def floor_dec(q, digits=9):
    """Conservative decimal lower bound <= q (exact rational floor)."""
    scale = 10 ** digits
    n = (q.numerator * scale) // q.denominator  # Python // is exact floor
    assert Fraction(n, scale) <= q
    return _format_scaled_int(n, digits)


def ceil_dec(q, digits=9):
    """Conservative decimal upper bound >= q (exact rational ceiling)."""
    scale = 10 ** digits
    n = -((-q.numerator * scale) // q.denominator)
    assert Fraction(n, scale) >= q
    return _format_scaled_int(n, digits)


def main():
    print("=== PC-90451 Exact Rational Counterexample Certification ===")
    n_bench = verify_proposer_disk_brackets()
    print(f"PASS proposer disk benchmark cross-check ({n_bench}/6 brackets verified)")

    # Clean explicit rational parameters for the counterexample
    params = dict(
        alpha=Fraction(-19, 20),       # -0.95
        beta=Fraction(1, 20),          # 0.05
        delta=Fraction(1, 10000),      # 1e-4
        tau=Fraction(1, 250),          # 0.004
        eps=Fraction(1, 250),          # 0.004
        eta=Fraction(1, 100),          # 0.01
        L_out=Fraction(1, 2),          # 0.5
        L_in=Fraction(1, 2),           # 0.5
        psi_hi=Fraction(11, 1000),     # 0.011 > psi(0.054) ~ 0.01020
        kappa_plus=Fraction(581, 1000),# 0.581
        k0=Fraction(604, 1000),        # 0.604
    )

    res = certify_counterexample(**params)

    print("PASS counterexample certified in exact rational arithmetic:")
    print(f"  Obstacle parameters: delta = {params['delta']}, beta = {params['beta']}, alpha = {params['alpha']}")
    print(f"  Auxiliary parameters: tau = {params['tau']}, eps = {params['eps']}, eta = {params['eta']}, "
          f"L_out = {params['L_out']}, L_in = {params['L_in']}, psi_hi = {params['psi_hi']}")
    print(f"  Certified pi bracket:  [{floor_dec(res['pi_lo'])}, {ceil_dec(res['pi_hi'])}]")
    print(f"  Slope bounds:          M_out^2 <= {ceil_dec(res['M_out_sq_hi'])}, M_in^2 <= {ceil_dec(res['M_in_sq_hi'])}")
    print(f"  Outer trace constants: A_out <= {ceil_dec(res['A_out_hi'])}, B_out <= {ceil_dec(res['B_out_hi'])}, C_out <= {ceil_dec(res['C_out_hi'])}")
    print(f"  Inner trace constants: A_in  <= {ceil_dec(res['A_in_hi'])}, B_in  <= {ceil_dec(res['B_in_hi'])}, C_in  <= {ceil_dec(res['C_in_hi'])}")
    print(f"  Perimeter radius lower bound: R > R0_lo >= {floor_dec(res['R0_lo'])} (> -1/alpha = {ceil_dec(-1/params['alpha'])})")
    print(f"  Inner condition:       |alpha_in|*(1 - delta) <= {ceil_dec(res['inner_cond_hi'])} <= 1")
    print(f"  Outer ground state:    kappa_+ * K_1/K_0 >= {floor_dec(res['mu_out_lo'])} >= |alpha_out| <= {ceil_dec(res['abs_alpha_out_hi'])}")
    print(f"  Disk trial condition:  F(k0 * R0_lo) <= {ceil_dec(res['F_k0_hi'])} <= -alpha*R0_lo - 1 >= {floor_dec(res['target_disk'])}")
    print(f"  Inner lower bound:     Lambda_in_lo   >= {floor_dec(res['Lambda_in_lo'])}")
    print(f"  Outer lower bound:     Lambda_out_lo  >= {floor_dec(res['Lambda_out_lo'])}")
    print(f"  Certified lower bound: lambda_2^alpha(E)   >= {floor_dec(res['Lambda_E_lo'])}")
    print(f"  Certified upper bound: lambda_2^alpha(E_R) <  {ceil_dec(res['Lambda_disk_hi'])} (= -({params['k0']})^2)")
    print(f"  Certified strict gap:  lambda_2^alpha(E) - lambda_2^alpha(E_R) > {floor_dec(res['gap_lo'])}")

    n_ctrl = run_negative_controls(params)
    print(f"PASS all {n_ctrl} negative-control tests rejected as expected")

    verdict = {
        "problem": "PC-90451",
        "claim": "disproved",
        "valid": True,
        "exact_rational_only": True,
        "alpha": str(params["alpha"]),
        "beta": str(params["beta"]),
        "delta": str(params["delta"]),
        "R_lower_bound": floor_dec(res["R0_lo"], 6),
        "lambda2_E_lower_bound": floor_dec(res["Lambda_E_lo"], 6),
        "lambda2_disk_upper_bound": ceil_dec(res["Lambda_disk_hi"], 6),
        "certified_strict_gap": floor_dec(res["gap_lo"], 6),
        "proposer_disk_benchmarks_passed": n_bench,
        "negative_controls_passed": n_ctrl,
    }
    print(json.dumps(verdict))
    return 0


if __name__ == "__main__":
    sys.exit(main())

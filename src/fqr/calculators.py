"""Exact closed-form resource calculators from Papers I, II, and III.

All rational inputs return exact ``fractions.Fraction`` results where applicable.
"""
from __future__ import annotations

from fractions import Fraction
import math
from typing import Any


def _to_fraction(value: int | str | float | Fraction) -> Fraction:
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        return Fraction(value)
    return Fraction(str(value))


def flat_bath_floor(n: int, s: int, mode: str = "dephasing") -> dict[str, Any]:
    """Exact flat-bath half-diamond error floor d_s = (1 - s^2 / R)_+ (Paper II, Thm 2.1).

    Parameters
    ----------
    n : int
        System dimension (n >= 1).
    s : int
        Flat bath dimension (s >= 1).
    mode : {"dephasing", "depolarization"}
        Target channel family (R = n for dephasing, R = n^2 for depolarization).
    """
    if n < 1 or s < 1:
        raise ValueError("n and s must be positive integers")
    if mode == "dephasing":
        R = n
    elif mode == "depolarization":
        R = n * n
    else:
        raise ValueError("mode must be 'dephasing' or 'depolarization'")
    err = max(Fraction(0), Fraction(1) - Fraction(s * s, R))
    return {
        "mode": mode,
        "system_dimension": n,
        "bath_dimension": s,
        "choi_rank_R": R,
        "exact_error": err,
        "error_float": float(err),
    }


def flat_bath_required_dim(n: int, eps: float | str | Fraction, mode: str = "dephasing") -> dict[str, Any]:
    """Exact minimum flat-bath dimension s_Phi(eps) = ceil(sqrt(R * (1 - eps))) (Paper II, Thm 2.1)."""
    if n < 1:
        raise ValueError("n must be a positive integer")
    eps_f = _to_fraction(eps)
    if not (Fraction(0) <= eps_f < Fraction(1)):
        raise ValueError("eps must satisfy 0 <= eps < 1")
    R = n if mode == "dephasing" else n * n if mode == "depolarization" else None
    if R is None:
        raise ValueError("mode must be 'dephasing' or 'depolarization'")
    target = R * (Fraction(1) - eps_f)
    # Exact integer ceiling of sqrt(num / den): find least s with s^2 * den >= num
    s = math.isqrt((target.numerator + target.denominator - 1) // target.denominator)
    while s * s * target.denominator < target.numerator:
        s += 1
    while s > 1 and (s - 1) * (s - 1) * target.denominator >= target.numerator:
        s -= 1
    return {
        "mode": mode,
        "system_dimension": n,
        "tolerance": eps_f,
        "required_bath_dimension": s,
    }


def beta_swap_error(z: float | str | Fraction, s: int) -> dict[str, Any]:
    """Exact qubit beta-swap half-diamond error e_s = (1 - z) z^(s-1) / (1 - z^s) (Paper III, Thm 6.4)."""
    if s < 1:
        raise ValueError("s must be a positive integer")
    zf = _to_fraction(z)
    if not (Fraction(0) < zf < Fraction(1)):
        raise ValueError("z = exp(-beta*E) must lie in (0, 1)")
    es = (Fraction(1) - zf) * (zf ** (s - 1)) / (Fraction(1) - zf ** s)
    return {
        "z": zf,
        "bath_dimension": s,
        "exact_error": es,
        "error_float": float(es),
    }


def balanced_exchange_bounds(R: int, eps: float | str | Fraction) -> dict[str, Any]:
    """Rigorous lower bound and explicit ladder upper bound for balanced-exchange thermal bath (Paper III, Prop F.12 / Thm 6.3).

    Lower bound: max over integer L >= 1 with L*eps < 1 of ceil((1 - L*eps) * R^L).
    Upper bound: exact ladder dimension (R^ceil(1/eps) - 1) // (R - 1).
    """
    if R < 2:
        raise ValueError("R must be an integer >= 2")
    eps_f = _to_fraction(eps)
    if not (Fraction(0) < eps_f < Fraction(1)):
        raise ValueError("eps must lie in (0, 1)")
    # Largest L with L * eps < 1
    L_max = (eps_f.denominator - 1) // eps_f.numerator
    best_lb = 1
    best_L = 1
    for L in range(1, L_max + 1):
        val = (Fraction(1) - L * eps_f) * (R ** L)
        lb = math.ceil(val)
        if lb > best_lb:
            best_lb = lb
            best_L = L
    L_ladder = math.ceil(Fraction(1) / eps_f)
    ladder_dim = (R ** L_ladder - 1) // (R - 1)
    return {
        "R": R,
        "tolerance": eps_f,
        "best_converse_L": best_L,
        "lower_bound_dimension": best_lb,
        "lower_bound_log2": math.log2(best_lb),
        "ladder_levels": L_ladder,
        "ladder_dimension": ladder_dim,
        "ladder_log2": math.log2(ladder_dim),
        "unconstrained_kraus_rank": 2 * R,
    }


def missing_mean_retention_threshold(
    h: float | str | Fraction,
    S: float | str | Fraction,
    K_H: float | str | Fraction,
) -> dict[str, Any]:
    """Sharp independent missing-mean disk threshold p_disk = (h + K_H) / (S + K_H) (Paper II, Prop 5.3)."""
    hf = _to_fraction(h)
    Sf = _to_fraction(S)
    Kf = _to_fraction(K_H)
    if Kf <= 0:
        raise ValueError("K_H must be positive")
    if Sf <= hf:
        raise ValueError("Retained score S must exceed comparison bound h for a strict crossing")
    p_disk = (hf + Kf) / (Sf + Kf)
    return {
        "comparison_bound_h": hf,
        "retained_score_S": Sf,
        "witness_norm_KH": Kf,
        "p_disk_exact": p_disk,
        "p_disk_float": float(p_disk),
    }


def projective_plane_loss_ranks(q: int) -> dict[str, Any]:
    """Exact minimum pure-environment ranks at the PG(2, q) loss threshold delta = 1/n (Paper I, Thms 7.1–7.2)."""
    if q < 2:
        raise ValueError("q must be a prime power >= 2")
    n = q * q + q + 1
    ranks = {
        "coherent_completion": q,
        "measured_erasure_flag": q + 1,
        "independent_erasure": n + q + 1,
    }
    qubits = {k: (r - 1).bit_length() for k, r in ranks.items()}
    return {
        "order_q": q,
        "inputs_n": n,
        "critical_basis_loss": Fraction(1, n),
        "ranks": ranks,
        "qubit_encodings": qubits,
        "dimension_ratio_ind_to_coh": Fraction(ranks["independent_erasure"], ranks["coherent_completion"]),
    }


def norm_cap_vs_affine_plane(q: int) -> dict[str, Any]:
    """Exact norm-cap vs. affine-plane routing separation and noisy dimension floor (Paper I, Thms 4.2 & 5.1)."""
    if q < 4 or (q & (q - 1)) != 0:
        raise ValueError("q must be a power of two >= 4")
    k = q ** 8
    m = q ** 4
    r_cap = (q ** 5) // 2
    r_plane = q ** 4
    eta_q = Fraction(2, q) - Fraction(3, q * q) + Fraction(1, q ** 3)
    return {
        "field_order_q": q,
        "inputs_k": k,
        "outputs_m": m,
        "r_cap": r_cap,
        "r_plane": r_plane,
        "rank_ratio": r_cap // r_plane,
        "noisy_floor_tv_exact": eta_q,
        "noisy_floor_tv_float": float(eta_q),
    }


def qutrit_thermal_floor(x: float | str | Fraction = 1) -> dict[str, Any]:
    """Bath-dimension-uniform qutrit thermal error floor 1 / (36 * C_LS(x)^2) (Paper III, Thm 6.2)."""
    xf = float(_to_fraction(x)) if isinstance(x, (str, Fraction, int)) else float(x)
    if not (0.0 < xf <= 1.0):
        raise ValueError("x = exp(-beta*Omega) must lie in (0, 1]")
    if x == 1 or x == "1" or x == Fraction(1):
        return {
            "x": Fraction(1),
            "C_LS": Fraction(7),
            "exact_floor": Fraction(1, 1764),
            "floor_float": 1.0 / 1764.0,
        }
    c_ls = 3.0 + xf + 1.0 / xf + math.sqrt(xf) + 1.0 / math.sqrt(xf)
    floor = 1.0 / (36.0 * c_ls * c_ls)
    return {
        "x": xf,
        "C_LS": c_ls,
        "exact_floor": None,
        "floor_float": floor,
    }

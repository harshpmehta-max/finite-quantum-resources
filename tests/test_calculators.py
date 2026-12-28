"""Unit tests for exact closed-form calculators in fqr.calculators."""
from fractions import Fraction
import pytest

from fqr.calculators import (
    balanced_exchange_bounds,
    beta_swap_error,
    flat_bath_floor,
    flat_bath_required_dim,
    missing_mean_retention_threshold,
    norm_cap_vs_affine_plane,
    projective_plane_loss_ranks,
    qutrit_thermal_floor,
)


def test_flat_bath_dephasing_and_depolarization():
    # n=16 dephasing: s=4 reaches zero error; s=2 has 1 - 4/16 = 3/4
    assert flat_bath_floor(16, 4, "dephasing")["exact_error"] == Fraction(0)
    assert flat_bath_floor(16, 2, "dephasing")["exact_error"] == Fraction(3, 4)
    # n=16 depolarization: R=256, s=8 -> 1 - 64/256 = 3/4, s=16 -> 0
    assert flat_bath_floor(16, 8, "depolarization")["exact_error"] == Fraction(3, 4)
    assert flat_bath_floor(16, 16, "depolarization")["exact_error"] == Fraction(0)
    # Required bath dimensions
    assert flat_bath_required_dim(16, "0", "dephasing")["required_bath_dimension"] == 4
    assert flat_bath_required_dim(16, "0", "depolarization")["required_bath_dimension"] == 16
    assert flat_bath_required_dim(16, "1/2", "dephasing")["required_bath_dimension"] == 3


def test_beta_swap_exact_error():
    # Paper III Section 6.2: z=1/2, s=7 -> e_7 = 1/(2^7 - 1) = 1/127
    res = beta_swap_error("1/2", 7)
    assert res["exact_error"] == Fraction(1, 127)
    # s=1 -> exact error 1
    assert beta_swap_error("1/3", 1)["exact_error"] == Fraction(1)


def test_balanced_exchange_r2_table():
    # Paper III / Master Overview Section 3.5 exact table for R=2
    r10 = balanced_exchange_bounds(2, "1/10")
    assert r10["lower_bound_dimension"] == 52
    assert r10["ladder_dimension"] == 1023

    r20 = balanced_exchange_bounds(2, "1/20")
    assert r20["lower_bound_dimension"] == 26215
    assert r20["ladder_dimension"] == 1048575

    r100 = balanced_exchange_bounds(2, "1/100")
    assert r100["lower_bound_dimension"] == (2**99 + 99) // 100
    assert r100["ladder_dimension"] == 2**100 - 1


def test_missing_mean_retention_threshold():
    res = missing_mean_retention_threshold(h="10", S="22", K_H="40")
    assert res["p_disk_exact"] == Fraction(50, 62)
    with pytest.raises(ValueError):
        missing_mean_retention_threshold(h="22", S="20", K_H="10")


def test_projective_plane_loss_ranks_q128():
    res = projective_plane_loss_ranks(128)
    assert res["inputs_n"] == 16513
    assert res["critical_basis_loss"] == Fraction(1, 16513)
    assert res["ranks"] == {
        "coherent_completion": 128,
        "measured_erasure_flag": 129,
        "independent_erasure": 16642,
    }
    assert res["qubit_encodings"] == {
        "coherent_completion": 7,
        "measured_erasure_flag": 8,
        "independent_erasure": 15,
    }


def test_norm_cap_vs_affine_plane_q128():
    res = norm_cap_vs_affine_plane(128)
    assert res["rank_ratio"] == 64
    assert res["r_cap"] == 128**5 // 2
    assert res["r_plane"] == 128**4
    assert res["noisy_floor_tv_exact"] == Fraction(2, 128) - Fraction(3, 128**2) + Fraction(1, 128**3)
    assert abs(res["noisy_floor_tv_float"] - 0.01544237) < 1e-6


def test_qutrit_thermal_floor():
    res = qutrit_thermal_floor(1)
    assert res["C_LS"] == Fraction(7)
    assert res["exact_floor"] == Fraction(1, 1764)

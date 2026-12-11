import numpy as np
import pytest

from siphotonics.slab import (
    SlabWaveguide,
    cutoff_thickness,
    field_profile,
    naive_sign_change_roots,
    solve_modes,
    tan_form_terms,
)

# 220 nm Si slab, air top cladding, SiO2 substrate, 1550 nm
SOI = SlabWaveguide(thickness=0.22, n_core=3.47, n_top=1.0, n_sub=1.44, wavelength=1.55)


def test_soi_slab_is_single_mode_in_each_polarisation():
    te = solve_modes(SOI, "TE")
    tm = solve_modes(SOI, "TM")
    assert [m.name for m in te] == ["TE0"]
    assert [m.name for m in tm] == ["TM0"]
    assert te[0].neff == pytest.approx(2.824653, abs=2e-6)
    assert tm[0].neff == pytest.approx(1.883435, abs=2e-6)
    assert tm[0].beta == pytest.approx(tm[0].neff * 2 * np.pi / 1.55)


def test_phase_form_root_satisfies_tan_form():
    tm0 = solve_modes(SOI, "TM")[0]
    lhs, rhs = tan_form_terms(SOI, tm0.neff, "TM")
    assert lhs == pytest.approx(rhs, rel=1e-9)


def test_naive_sign_change_search_finds_spurious_roots():
    # The tan form has poles; counting every sign change reports extra "modes".
    roots = naive_sign_change_roots(SOI, "TM")
    assert len(roots) > 1
    true = solve_modes(SOI, "TM")[0].neff
    assert np.min(np.abs(roots - true)) < 1e-3


def test_symmetric_slab_mode_count_matches_v_number():
    # Symmetric slab: TE mode count = ceil(V / pi), V = k0 d NA.
    n1, n2, lam = 1.5, 1.45, 1.0
    na = np.sqrt(n1**2 - n2**2)
    d = 2.5 * np.pi / (2 * np.pi / lam * na)  # V = 2.5 pi
    wg = SlabWaveguide(thickness=d, n_core=n1, n_top=n2, n_sub=n2, wavelength=lam)
    assert len(solve_modes(wg, "TE")) == 3


@pytest.mark.parametrize("pol", ["TE", "TM"])
@pytest.mark.parametrize("order", [0, 1, 2])
def test_cutoff_thickness_brackets_mode_appearance(pol, order):
    hc = cutoff_thickness(order, 3.47, 1.0, 1.44, 1.55, pol)
    below = SlabWaveguide(hc * 0.999, 3.47, 1.0, 1.44, 1.55)
    above = SlabWaveguide(hc * 1.001, 3.47, 1.0, 1.44, 1.55)
    assert len(solve_modes(below, pol)) == order
    assert len(solve_modes(above, pol)) == order + 1


def test_te_and_tm_coincide_for_weak_guidance():
    wg = SlabWaveguide(thickness=4.0, n_core=1.4501, n_top=1.45, n_sub=1.45, wavelength=1.55)
    te, tm = solve_modes(wg, "TE")[0], solve_modes(wg, "TM")[0]
    assert te.neff == pytest.approx(tm.neff, abs=1e-8)


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_field_profile_satisfies_boundary_conditions(pol):
    mode = solve_modes(SOI, pol)[0]
    h, d = SOI.thickness, 1e-7
    rt, rs = SOI.ratios(pol)
    f = lambda x: field_profile(SOI, mode, np.array([x]))[0]  # noqa: E731
    for x0, r in [(0.0, rt), (-h, rs)]:
        assert f(x0 - d) == pytest.approx(f(x0 + d), abs=1e-5)
        # derivative / eps is continuous for TM, derivative for TE
        inside = (f(x0 - d) - f(x0 - 3 * d)) / (2 * d) if x0 == 0 else (f(x0 + 3 * d) - f(x0 + d)) / (2 * d)
        outside = (f(x0 + 3 * d) - f(x0 + d)) / (2 * d) if x0 == 0 else (f(x0 - d) - f(x0 - 3 * d)) / (2 * d)
        assert inside * r == pytest.approx(outside, rel=1e-3)


def test_invalid_inputs():
    with pytest.raises(ValueError):
        SlabWaveguide(0.22, n_core=1.4, n_top=1.0, n_sub=1.44)
    with pytest.raises(ValueError):
        solve_modes(SOI, "TX")

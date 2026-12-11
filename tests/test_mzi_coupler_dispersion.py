import numpy as np
import pytest

from siphotonics import coupler, dispersion, mzi

L = 1000.0  # um
DN = 0.039236  # sensing-minus-reference n_eff (water vs air, 70 deg strip)


def test_transmission_is_half_at_quadrature():
    lam, _ = mzi.quadrature_wavelengths(DN, L, 1.50, 1.60)
    assert lam.size > 0
    assert np.allclose(mzi.transmission(lam, DN, L), 0.5, atol=1e-9)


def test_quadrature_wavelengths_are_sorted_and_in_range():
    lam, sign = mzi.quadrature_wavelengths(DN, L, 1.53, 1.565)
    assert np.all(np.diff(lam) > 0)
    assert np.all((lam >= 1.53) & (lam <= 1.565))
    assert set(np.unique(sign)) <= {-1.0, 1.0}


def test_intensity_sensitivity_matches_finite_difference():
    s_wg = 0.136
    lam = np.linspace(1.54, 1.56, 7)
    dn_clad = 1e-7
    t0 = mzi.transmission(lam, DN, L)
    t1 = mzi.transmission(lam, DN + s_wg * dn_clad, L)
    numeric = (t1 - t0) / dn_clad
    assert np.allclose(mzi.intensity_sensitivity(lam, DN, L, s_wg), numeric, rtol=1e-4, atol=1e-2)


def test_sensitivity_peaks_at_quadrature_not_transmission_peak():
    lam = np.linspace(1.53, 1.565, 200001)
    s = np.abs(mzi.intensity_sensitivity(lam, DN, L, 0.136))
    t = mzi.transmission(lam, DN, L)
    # The 1/lambda prefactor shifts the maximum very slightly off exact quadrature.
    assert t[np.argmax(s)] == pytest.approx(0.5, abs=0.01)


def test_fsr_matches_fringe_spacing_for_constant_dn():
    lam, _ = mzi.quadrature_wavelengths(DN, L, 1.0, 3.0)
    # quadrature points of the same slope sign are one FSR apart
    spacing = lam[2] - lam[0]
    mid = 0.5 * (lam[0] + lam[2])
    assert spacing == pytest.approx(mzi.fsr(mid, DN, L), rel=2e-3)


def test_waveguide_sensitivity_and_lod():
    s = mzi.waveguide_sensitivity(2.454035, 2.454716, 1.330, 1.335)
    assert s == pytest.approx(0.1362, abs=1e-4)
    lod = mzi.limit_of_detection(1.55, L, s, phase_resolution=1e-3)
    assert lod == pytest.approx(1e-3 * 1.55 / (2 * np.pi * L * s))


def test_coupling_length_and_power_transfer():
    lc = coupler.coupling_length(2.522537, 2.517533, 1.55)
    assert lc == pytest.approx(154.88, abs=0.01)
    assert coupler.cross_power(lc, lc) == pytest.approx(1.0)
    assert coupler.cross_power(0.5 * lc, lc) == pytest.approx(0.5)
    assert coupler.coupling_coefficient(2.522537, 2.517533) == pytest.approx(np.pi / (2 * lc))


def test_gap_fit_recovers_exponential():
    gap = np.linspace(0.1, 0.4, 7)
    lc = 20.0 * np.exp(gap / 0.09)
    l0, g0 = coupler.fit_gap_dependence(gap, lc)
    assert l0 == pytest.approx(20.0, rel=1e-9)
    assert g0 == pytest.approx(0.09, rel=1e-9)


def test_group_index_of_known_dispersion():
    lam = np.linspace(1.5, 1.6, 11)
    neff = 2.4 - 1.1 * (lam - 1.55) + 0.3 * (lam - 1.55) ** 2
    fit = dispersion.fit_neff(lam, neff, degree=2)
    expected = neff - lam * (-1.1 + 0.6 * (lam - 1.55))
    assert np.allclose(fit.group_index(lam), expected, atol=1e-10)
    assert fit.residual_rms < 1e-12

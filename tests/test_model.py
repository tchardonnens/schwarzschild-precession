import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from s2orbit import GRAVITY_2020 as S2_FIT
from s2orbit import AU_YR_IN_KM_S, C_AU_YR, frequency_shift, precession_per_orbit, simulate
from s2orbit.model import C_KM_S

ARCMIN = np.degrees(1) * 60


def advance(star, orbits=3):
    return np.diff(simulate(star, orbits, n=11).omega_peri)


def test_period_matches_published_fit():
    assert S2_FIT.period == pytest.approx(16.0455, abs=0.0013)


def test_newton_closes_and_conserves_energy():
    star = S2_FIT.with_(f_sp=0)
    assert np.abs(advance(star)).max() * ARCMIN < 1e-6
    o = simulate(star, 3)
    energy = o.v**2 / 2 - star.gm / o.r
    assert np.ptp(energy) / abs(energy[0]) < 1e-9


def test_gr_precession_matches_theory():
    assert precession_per_orbit(S2_FIT) * ARCMIN == pytest.approx(12.1, abs=0.1)
    assert advance(S2_FIT) == pytest.approx(precession_per_orbit(S2_FIT), rel=2e-3)


def test_mercury_43_arcsec_per_century():
    mercury = S2_FIT.with_(mass=1.0, a_mas=0.38709893 * 1000 / S2_FIT.distance, e=0.20563)
    per_century = np.degrees(precession_per_orbit(mercury)) * 3600 * 100 / mercury.period
    assert per_century == pytest.approx(42.98, abs=0.02)


def test_extended_mass_precesses_backwards():
    assert (advance(S2_FIT.with_(f_sp=0, extended_mass=3000)) < 0).all()


def test_pericentre_distance_speed_and_date():
    o = simulate(S2_FIT, 1, n=100001)
    assert o.t_peri[0] == pytest.approx(2018.379, abs=0.002)
    assert o.r.min() == pytest.approx(120, abs=2)
    assert o.v.max() * AU_YR_IN_KM_S == pytest.approx(7700, abs=60)


def test_velocities_agree_with_sky_track():
    """Independent check of the projection: differentiate positions numerically."""
    o = simulate(S2_FIT, 1, n=200001)
    away = (o.t_obs - o.t_emit) * C_AU_YR
    numeric = np.gradient(away, o.t_emit) * AU_YR_IN_KM_S
    assert np.abs(numeric - o.v_r)[1:-1].max() < 1


def test_shift_terms():
    # A star at rest far away is not shifted; one receding is redshifted.
    assert frequency_shift(1e12, 0, 0, S2_FIT.gm).total == pytest.approx(0, abs=1e-9)
    v = 1000 / AU_YR_IN_KM_S
    assert frequency_shift(1e12, v, v, S2_FIT.gm).total > 0
    s = simulate(S2_FIT, 1, n=100001).shift
    # GRAVITY (2018) measured a combined relativistic redshift near 200 km/s at pericentre.
    assert ((s.transverse + s.gravitational) * C_KM_S).max() == pytest.approx(200, abs=10)
    # The three leading terms capture the full product to better than 0.05 %.
    assert np.abs(s.total - s.doppler - s.transverse - s.gravitational).max() < 5e-4


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
@pytest.mark.parametrize("changes", [{}, {"f_sp": 0.0}, {"f_sp": 2.0, "extended_mass": 10000.0}])
def test_website_engine_matches_python(changes):
    """The browser version is a separate implementation; both must give the same orbit."""
    star = S2_FIT.with_(**changes)
    times = np.linspace(star.t_apo, star.t_apo + 60, 400)
    engine = Path(__file__).parents[1] / "docs" / "s2.js"
    script = (f"const S=require({json.dumps(str(engine))});"
              f"const o=S.simulate({{fSP:{star.f_sp},mExt:{star.extended_mass}}},60);"
              f"console.log(JSON.stringify({json.dumps(times.tolist())}.map(t=>{{"
              "const s=o.at(t);return [s.ra,s.dec,s.vr,s.z]})))")
    js = np.array(json.loads(subprocess.run(["node", "-e", script], capture_output=True,
                                            text=True, check=True).stdout)).T
    o = simulate(star, times=times)
    assert np.abs(js[0] - o.sky[0]).max() < 1e-6   # arcsec, i.e. 1 microarcsecond
    assert np.abs(js[1] - o.sky[1]).max() < 1e-6
    assert np.abs(js[2] - o.v_r).max() < 0.1       # km/s
    assert np.abs(js[3] - o.shift.total).max() < 1e-6

"""First post-Newtonian (1PN) model of a star orbiting a Schwarzschild black hole.

Units are au, Julian years and solar masses. The motion stays in one plane (no
black-hole spin), so it is integrated in 2D and then rotated onto the sky.

Sky axes follow the observers' convention: north = +Dec, east = +RA, and
``away`` along the line of sight, positive when the star is *behind* Sgr A*.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp

GM_SUN = (0.01720209895 * 365.25) ** 2  # au^3 / yr^2
C_AU_YR = 63241.077                     # speed of light, au / yr
AU_YR_IN_KM_S = 4.740470
C_KM_S = 299792.458
# Brackett-gamma, the hydrogen line used to measure S2's radial velocity (2.1661 um)
BR_GAMMA_HZ = 299792458.0 / 2.1661e-6


@dataclass(frozen=True)
class S2:
    """Osculating elements at the 2010 apocentre, plus the central mass."""
    mass: float = 4.261e6      # Msun
    distance: float = 8246.7   # pc
    a_mas: float = 125.058     # semi-major axis on the sky, mas
    e: float = 0.884649
    inc: float = 134.567       # deg
    omega: float = 66.263      # argument of pericentre, deg
    Omega: float = 228.171     # position angle of the ascending node, deg
    t_peri: float = 2018.37900
    f_sp: float = 1.0          # 0 = Newton, 1 = general relativity
    extended_mass: float = 0.0  # Msun inside S2's apocentre (Plummer sphere)
    plummer_mas: float = 300.0  # Plummer scale length, mas

    @property
    def gm(self) -> float:
        return GM_SUN * self.mass

    @property
    def a(self) -> float:
        """Semi-major axis in au (mas x pc / 1000 = au)."""
        return self.a_mas * self.distance / 1000.0

    @property
    def period(self) -> float:
        """Keplerian period in years."""
        return 2 * np.pi * np.sqrt(self.a**3 / self.gm)

    @property
    def t_apo(self) -> float:
        return self.t_peri - self.period / 2

    def with_(self, **changes) -> "S2":
        return replace(self, **changes)


#: Best fit of GRAVITY Collaboration (2020), A&A 636, L5, Table E.1
GRAVITY_2020 = S2()


def precession_per_orbit(star: S2) -> float:
    """Leading-order pericentre advance, radians per orbit: f_SP 6 pi GM / (c^2 a (1-e^2))."""
    return star.f_sp * 6 * np.pi * star.gm / (C_AU_YR**2 * star.a * (1 - star.e**2))


def _acceleration(star: S2):
    gm, k = star.gm, star.f_sp * star.gm / C_AU_YR**2
    b = star.plummer_mas * star.distance / 1000.0
    r_apo = star.a * (1 + star.e)
    # Total Plummer mass such that `extended_mass` lies inside S2's apocentre
    gm_ext = GM_SUN * star.extended_mass * (1 + (b / r_apo) ** 2) ** 1.5

    def rhs(_t, s):
        x, y, vx, vy = s
        r2 = x * x + y * y
        r = np.sqrt(r2)
        v2 = vx * vx + vy * vy
        rdotv = x * vx + y * vy
        radial = -gm / r**3 + k / r**3 * (4 * gm / r - v2) - gm_ext / (r2 + b * b) ** 1.5
        along_v = 4 * k * rdotv / r**3
        return [vx, vy, radial * x + along_v * vx, radial * y + along_v * vy]

    return rhs


@dataclass(frozen=True)
class Shift:
    """Redshift z = (f_emitted - f_received) / f_received and its three leading terms."""
    doppler: np.ndarray        # classical, v_r / c
    transverse: np.ndarray     # special relativity, v^2 / 2c^2
    gravitational: np.ndarray  # Einstein effect, GM / r c^2
    total: np.ndarray          # full product, includes the small cross terms

    def received(self, emitted_hz: float = BR_GAMMA_HZ) -> np.ndarray:
        return emitted_hz / (1 + self.total)


def frequency_shift(r, v, v_r, gm: float) -> Shift:
    """Shift of light emitted at distance r (au), speed v, recession speed v_r (au/yr)."""
    r, v, v_r = (np.asarray(q, float) for q in (r, v, v_r))
    beta, beta_r, phi = v / C_AU_YR, v_r / C_AU_YR, gm / (r * C_AU_YR**2)
    total = (1 + beta_r) / np.sqrt((1 - beta**2) * (1 - 2 * phi)) - 1
    return Shift(beta_r, beta**2 / 2, phi, total)


@dataclass(frozen=True)
class Orbit:
    star: S2
    t_emit: np.ndarray   # yr, when the light left the star
    plane: np.ndarray    # (4, n): x, y, vx, vy in the orbital plane, x toward 2010's pericentre
    t_peri: np.ndarray   # emission times of every pericentre passage
    omega_peri: np.ndarray  # direction of each pericentre in the plane, rad

    @property
    def r(self):
        return np.hypot(*self.plane[:2])

    @property
    def v(self):
        return np.hypot(*self.plane[2:])

    def _rotate(self, p, q):
        s = self.star
        w, i, W = np.radians([s.omega, s.inc, s.Omega])
        cw, sw, ci, si, cW, sW = np.cos(w), np.sin(w), np.cos(i), np.sin(i), np.cos(W), np.sin(W)
        north = p * (cW * cw - sW * sw * ci) + q * (-cW * sw - sW * cw * ci)
        east = p * (sW * cw + cW * sw * ci) + q * (-sW * sw + cW * cw * ci)
        away = p * (sw * si) + q * (cw * si)
        return east, north, away

    @property
    def sky(self):
        """(dRA, dDec) in arcsec; dRA is a true angle on the sky, i.e. already x cos(Dec)."""
        east, north, _ = self._rotate(*self.plane[:2])
        return east / self.star.distance, north / self.star.distance

    @property
    def v_r(self):
        """Recession velocity in km/s (positive = moving away)."""
        return self._rotate(*self.plane[2:])[2] * AU_YR_IN_KM_S

    @property
    def t_obs(self):
        """Arrival time, relative to light from Sgr A*: adds the Roemer delay."""
        return self.t_emit + self._rotate(*self.plane[:2])[2] / C_AU_YR

    @property
    def shift(self) -> Shift:
        return frequency_shift(self.r, self.v, self.v_r / AU_YR_IN_KM_S, self.star.gm)

    @property
    def periapsis_angle(self):
        """Direction of the instantaneous (osculating) pericentre, rad, starting at 0."""
        x, y, vx, vy = self.plane
        h = x * vy - y * vx
        gm = self.star.gm
        ex = vy * h / gm - x / self.r
        ey = -vx * h / gm - y / self.r
        return np.unwrap(np.arctan2(ey, ex))


def simulate(star: S2 = GRAVITY_2020, orbits: float = 1.0, times=None, n: int = 4001) -> Orbit:
    """Integrate from the 2010 apocentre. `times` (yr, emission) overrides `orbits` and `n`."""
    t0 = star.t_apo
    if times is None:
        times = np.linspace(t0, t0 + orbits * star.period, n)
    times = np.asarray(times, float)
    if times.min() < t0 - 1e-9:
        raise ValueError(f"times must start at or after the 2010 apocentre ({t0:.3f})")
    r0 = star.a * (1 + star.e)
    v0 = np.sqrt(star.gm / star.a * (1 - star.e) / (1 + star.e))

    def at_apsis(_t, s):
        return s[0] * s[2] + s[1] * s[3]
    at_apsis.direction = 1  # r stops shrinking and starts growing: pericentre

    sol = solve_ivp(_acceleration(star), (t0, max(times.max(), t0 + 1e-6)), [-r0, 0, 0, -v0],
                    method="DOP853", rtol=1e-12, atol=1e-12, dense_output=True, events=at_apsis)
    if not sol.success:
        raise RuntimeError(sol.message)
    keep = np.hypot(*sol.y_events[0][:, :2].T) < star.a if len(sol.t_events[0]) else slice(0)
    ev_t, ev_y = sol.t_events[0][keep], sol.y_events[0][keep]
    angle = np.unwrap(np.arctan2(ev_y[:, 1], ev_y[:, 0])) if len(ev_t) else np.array([])
    return Orbit(star, times, sol.sol(times), ev_t, angle)



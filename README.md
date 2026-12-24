# Schwarzschild precession of S2

S2 is a star on a 16-year orbit around Sgr A\*, the supermassive black hole at the centre of our galaxy. General relativity makes its ellipse turn by about 12 arcminutes per orbit. This project simulates that orbit and the frequency shift of the star's light, separating the first-order Doppler, second-order (transverse) Doppler and gravitational (Einstein) effects.

**Interactive version:** [tchardonnens.github.io/schwarzschild-precession](https://tchardonnens.github.io/schwarzschild-precession/), served from `docs/`. It also works offline: open `docs/index.html` in a browser.

![S2 orbiting Sgr A*, with precession drawn 60 times larger](figures/S2-SgrA.gif)

## Run it

```bash
pip install -e ".[dev]"      # or: conda env create -f environment.yml && conda activate s2orbit
python precession.py         # regenerates figures/ (add --no-gif to skip the animation)
jupyter lab precession.ipynb # step-by-step notebook, in French
pytest                       # physics checks
```

```python
from s2orbit import GRAVITY_2020, simulate

orbit = simulate(GRAVITY_2020, orbits=2)
orbit.sky               # (ΔRA, ΔDec) in arcsec
orbit.v_r               # line-of-sight velocity, km/s
orbit.shift.received()  # received Brackett-γ frequency, Hz

simulate(GRAVITY_2020.with_(f_sp=0))              # Newton
simulate(GRAVITY_2020.with_(extended_mass=3000))  # add unseen mass, in solar masses
```

## Results

| Quantity | This model | Published |
|---|---|---|
| Period | 16.045 yr | 16.0455 ± 0.0013 yr |
| Precession per orbit | 12.17′ | 12.1′ |
| Closest approach | 119 au, 7,736 km/s | about 120 au, about 7,700 km/s |
| Peak relativistic redshift | 206 km/s | about 200 km/s |

![Newtonian and relativistic orbits](figures/orbit.png)
![Received frequency and relativistic redshift](figures/frequency-shift.png)
![The ellipse turns in steps](figures/precession-steps.png)
![Line-of-sight velocity](figures/line-of-sight-velocity.png)

## Model

First post-Newtonian equation of motion, with orbital elements from GRAVITY Collaboration (2020), Table E.1. The light-travel delay across the orbit is included in observed dates. Not included: black-hole spin, higher post-Newtonian orders, light bending, and perturbations from individual stars.

`s2orbit/model.py` holds the Python model and `docs/s2.js` a separate browser version. The tests check that they agree to within a microarcsecond.

## What changed from the 2022 version

- **Doppler shift.** `vr` was fixed at 7700 km/s (S2's total speed at pericentre) and the radial velocity was used as the total speed, so the frequency curve was almost flat.
- **Einstein effect.** It was described here but missing from the formula.
- **Starting position.** A missing cos(Dec) factor moved S2 12% too close in RA, making pericentre 22 days early.
- **Animation.** The displayed shift was read at the wrong time index, covering 84 days while the star ran 119 orbits.
- **Velocity plot.** Time was in Gyr but labelled in years, and velocities included 11 km/s of solar motion.
- **Dependencies.** galpy and rebound are no longer needed; the old code does not run on current galpy.

## References

- GRAVITY Collaboration (2020), [Detection of the Schwarzschild precession in the orbit of the star S2](https://arxiv.org/abs/2004.07187)
- GRAVITY Collaboration (2022), [Mass distribution in the Galactic Center](https://arxiv.org/abs/2112.07478)
- GRAVITY Collaboration (2024), [Improving constraints on the extended mass distribution](https://arxiv.org/abs/2409.12261)
- GRAVITY Collaboration (2018), [Detection of the gravitational redshift in the orbit of S2](https://arxiv.org/abs/1807.09409)
- [Nobel Prize in Physics 2020](https://www.nobelprize.org/prizes/physics/2020/summary/)

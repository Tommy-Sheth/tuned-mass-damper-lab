# Tuned Mass Damper Lab

An interactive model of the **660-tonne pendulum damper inside Taipei 101**, built for our PH 217 (Classical Mechanics)
group project at IIT Bombay, *Stabilising a Tower: the Taipei 101 Tuned Mass Damper*, under Prof. Prashant Kumar.

**[Open the live simulation →](https://tommy-sheth.github.io/tuned-mass-damper-lab/)**

![The simulation page during a synthetic wind storm](docs/screenshot.png)

The page models the tower's first sway mode as one mass on a spring, with the damper as a pendulum hanging inside it.
Pick a load, press **Play**, and every plot, table and number on the page updates. It is a single HTML file with no
libraries and no network access.

## What it shows

| | No damper | With damper |
|---|---|---|
| Peak acceleration in 50 random 10-minute storms (mean) | 7.15 milli-g | **4.72 milli-g** (−34%) |
| RMS sway under a white-noise force | 1 | **0.584** (−42%) |
| Worst-case dynamic amplification | 33.3 | **9.3** |

The 42% cut in RMS sway is what you would get by raising the tower's own structural damping from 1.5% to 4.4%.

**The physics.** With the floor displacement $x$ and the pendulum's displacement $y$,

$$M\ddot x + c\dot x + kx - c_d(\dot y-\dot x) - k_d(y-x) = F(t) - \Gamma M a_g(t),$$
$$m\ddot y + c_d(\dot y-\dot x) + k_d(y-x) = -m a_g(t),$$

where gravity supplies the pendulum's stiffness $k_d = mg/L$ and the hydraulic dampers supply $c_d$. The page solves
these exactly over each time step (the same scheme as the Python model), for:

- **Loads:** a synthetic von Kármán wind storm, a steady push, a frequency sweep, a single gust, free release, the
  1940 El Centro record, long-period shaking and a near-fault pulse.
- **Frequency response,** with Den Hartog's fixed points P and Q.
- **Tuning:** a map of RMS sway against tuning ratio and damper damping, the textbook tuning formulas
  (Den Hartog, Warburton, Sadek et al.) and a numerical search for the best tuning for four different goals.

<p align="center">
  <img src="docs/frequency_response.png" width="48%" alt="Frequency response with and without the damper">
  <img src="docs/tuning.png" width="48%" alt="Map of RMS sway against tuning and damper damping">
</p>

A typhoon can shift the tower's period: a 6.5% shift raises the resonant peak by 69%, which is why a passive damper
needs careful tuning.

## Is it correct?

There are two independent checks.

1. **The page checks itself.** On load it runs 43 comparisons against reference values from our Python model: fixed
   points, peaks, average sway, wind, time stepping, energy balance, earthquakes and the optimisers. Open the
   "checks" section at the bottom of the page to see them, or run them headless:

   ```bash
   pip install playwright && playwright install chromium
   python verify/run_page_checks.py
   # or, with an installed Chrome:  CHROME=/usr/bin/google-chrome python verify/run_page_checks.py
   ```

   Expected result (`verify/expected_page_checks.txt`): *"The page and the Python model agree on all 43 checks."*

2. **A separate Python model** (`verify/tmdcheck.py`), written from the equations alone, reproduces the report's main
   numbers:

   ```bash
   pip install numpy scipy
   python verify/python_check.py
   ```

   Expected output (`verify/expected_python_output.txt`): for example, Design B gives `f = 0.9868`,
   `zeta_d = 0.0641`, `L = 11.34 m`, an RMS sway ratio of `0.584`, and 7.15 → 4.72 milli-g over 50 random storms.

## Run it locally

Download the repository and open `index.html` in any browser.

## Files

| File | What it is |
|---|---|
| `index.html` | the whole simulation (physics, plots, animation, controls, embedded earthquake records and fonts) |
| `verify/tmdcheck.py` | independent Python model |
| `verify/python_check.py` | prints the main numbers of the report |
| `verify/run_page_checks.py` | runs the page's own 43 checks in a headless browser |
| `verify/expected_*.txt` | the outputs we got when we ran the two scripts |
| `docs/` | images for this README |

## Credits

Team: Rudra Mukadam, Vineet and Riya Shinde. Guide: Prof. Prashant Kumar, Department of Physics, IIT Bombay.
Rudra led the derivations and wrote the first version of the simulation page.

Sources for the building and damper data are listed in the page's References section. The El Centro 1940 record is
from the [NHERI SimCenter EE-UQ examples](https://github.com/NHERI-SimCenter/EE-UQ).

## License

[MIT](LICENSE)

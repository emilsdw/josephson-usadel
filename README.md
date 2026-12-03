# The Josephson effect

This project was originally developed by Erik Pakozdi Sande, Emil Sebastian Dyrseth Wullum, and Sigve Gravem Isaksen as part of the course **TMA4320 – Introduction to Scientific Computation** at NTNU in 2025. We have also revisited and published the other two projects from that semester, Project 1 (Model of a random walk in a ratchet potential) and Project 3 (Simulation of phase separation in a binary mixture), which can be found on our respective GitHub profiles.

Erik Pakozdi Sande and Emil Sebastian Dyrseth Wullum have since revisited and further developed this project, fixing bugs, improving the code structure, and reorganizing the implementation.

ChatGPT was used as an AI-assisted tool to help convert the original Jupyter Notebook into a GitHub repository, making the project more accessible and easier to navigate. It was also used to help document and present the previous coding work.

The original assignment associated with this project can be found on the TMA4320 course website for the spring 2025 semester: [https://wiki.math.ntnu.no/tma4320/2025v/start](https://wiki.math.ntnu.no/tma4320/2025v/start)

This numerical physics project studies the density of states and current in a diffusive superconductor–normal metal–superconductor junction. The [project notebook](notebooks/josephson_effect.ipynb) follows the two exercises in order.

1. Solve an initial-value problem with adaptive Runge–Kutta RK3(2). Use the secant method for shooting, and compare the boundary-value solution with SciPy.
2. Solve the Usadel equation in its Riccati form. Compare normal and superconducting leads, vary the wire length, check the spectral current along the wire and integrate it over energy for different phase differences.

![Midpoint density of states for three wire lengths](figures/density_of_states.png)

The calculation uses dimensionless energies in units of the superconducting gap. The current–phase plot uses the energy interval $0\leq\epsilon\leq2$ and the phase convention $\Delta\phi=\phi_L-\phi_R$.

## Run

From this folder, create an environment and open the notebook.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
jupyter lab notebooks/josephson_effect.ipynb
```

Use Restart Kernel and Run All Cells to repeat both exercises. The phase sweep solves a boundary-value problem at 101 energies for each of ten phase differences and takes most of the runtime.

| Path | Contents |
| --- | --- |
| [ode.py](src/josephson/ode.py) | `runge_kutta_32` and `secant_method` |
| [riccati.py](src/josephson/riccati.py) | Functions for converting four complex spin matrices to and from a real 32-component vector |
| [usadel.py](src/josephson/usadel.py) | `derivative_of_vector`, `fun`, `bc_0`, `Ricatti_variables` and `bc` |
| [observables.py](src/josephson/observables.py) | Green function, density of states, current integrand and energy integral |
| [figures/](figures/) | Selected plots from the notebook |

Run `python scripts/run_simulation.py` to recompute the figures, or add `--from-saved` to export the plots already in the notebook.

[MIT License](LICENSE)

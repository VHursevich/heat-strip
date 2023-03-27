# Cooling a strip

Heat one face of a 10 cm wall from 15 to 75 °C. Keep the opposite face at 15 °C. How long does it take the seam between the layers to get warm?

![Computed temperature profiles at 15 seconds, 10 minutes, 2 hours and 4 hours](profiles.svg)

```sh
python3 wall.py --svg profiles.svg
python3 wall.py --conductivity 1 --svg equal.svg
python3 wall.py --method cn --dt 1 --steps 600 > first-ten-minutes.csv
```

The abrupt slope change at 5 cm comes from the conductivity ratio. Both layers carry the same steady flux, so a less conductive material needs a steeper temperature gradient. Set the second conductivity to 1 to remove the kink. The different heat capacities still affect the transient.

## Two discretizations

[rod.py](rod.py) is the original explicit scheme with fixed endpoints. Run `python3 example.py` for the terminal demo. The ratio in `evolve(values, ratio, steps)` is diffusivity × time step / spacing² and must stay at or below 0.5.

[conduction.py](conduction.py) stores a temperature at the **center** of each cell. Each pair of neighboring half cells contributes a thermal resistance in series. A shared face uses the harmonic mean of their conductivities. The outer halves are either insulated or coupled to a fixed temperature.

```python
from conduction import Layer, Strip

# Conductivity, volumetric heat capacity, initial temperature, power density
cells = [Layer(1.0, 1.8e6, 15, 4000)] * 8 + [Layer(0.12, 1.2e6, 15)] * 8
wall = Strip(cells, dx=0.005, dt=10, theta=1)
for temperature in wall.simulate(60):
    print(wall.heat(temperature))
```

With insulated faces the heater adds 160 J/m² every second. Heat is measured relative to 0 °C. The examples use illustrative material parameters and assume constant properties and unit cross-section.

## Choosing a time step

* Backward Euler (`theta=1`) damps steep changes. It is the default in the wall experiment.
* Crank–Nicolson (`theta=0.5`) averages the old and new fluxes. A large step can produce oscillations after a sudden boundary change.
* Forward Euler (`theta=0`) checks each cell's outgoing weights. Boundary cells can impose a stricter limit than the interior. Try `python3 wall.py --method explicit --dt 0.5`.

The implicit schemes factor a tridiagonal matrix once and reuse the factors for each step. The CSV names each temperature column by cell-center depth in metres.

Requires Python 3.10+ and the standard library. Run `python3 -m unittest` for energy balance, the steady resistance solution and convergence against a decaying sine mode.

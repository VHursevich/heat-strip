# Cooling a strip

A thin strip starts cold except for one hot spot. The simplest explicit discretization can make the hottest point get hotter if you take too large a step.

```sh
python3 example.py
```

Each row of the terminal output shows another ten steps on the same intensity scale. Change the initial profile in [example.py](example.py).

`evolve(values, ratio, steps)` yields the initial state and every subsequent state. The ratio is diffusivity × time step / spacing². The explicit solver accepts values through 0.5. Both ends are held fixed. Check a steady linear profile with `python3 -m unittest`.

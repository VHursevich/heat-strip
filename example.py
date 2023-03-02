from rod import evolve

shades = " .:-=+*#%@"
for t, state in enumerate(evolve([0] * 20 + [1] * 7 + [0] * 20, 0.42, 120)):
    if t % 10 == 0:
        print(f"{t:3} |" + "".join(shades[round(v * 9)] for v in state) + "|")

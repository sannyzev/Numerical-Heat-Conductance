# Numerical Heat Conductance

I wrote this Python program to work out how a heated rod cools down when both of its ends are kept at 0 °C. It solves the heat conductance equation numerically with the Crank-Nicolson method and draws the results as charts.

The [report](docs/report) explains the maths behind it. It also compares the method with the simpler explicit method and with the analytical solution.

![Temperature along a rod that starts at 500 °C, from 0 to 600 seconds](docs/screenshots/rod-600s.png)

## What it does

**The program**

- **Temperature along the rod**: the first chart has a line for each timestep, so you can see the rod cool down from its ends. Long runs only show some of the timesteps.
- **Temperature over time**: the second chart follows one point in the rod. It's calculated three times: with your settings, with half the timestep and with half the distance between the nodes. That shows how much the settings affect the result.
- **Starting temperature**: the whole rod at 500 °C, or a curve that goes up to 650 °C in the middle.
- **Settings**: you can change the length of the rod, the time and the size of the steps. If they don't fit together, the program tells you what's wrong.

**The report**

- Works out the equations for the explicit method and the Crank-Nicolson method.
- Compares the errors of both methods.
- Shows what happens when the explicit method becomes unstable.

| Along the rod | Over time |
| --- | --- |
| ![Chart with the temperature along the rod every 10 seconds](docs/screenshots/along-the-rod.png) | ![Chart with the temperature at 20 cm, calculated with three different settings](docs/screenshots/over-time.png) |

## About the results

This is the temperature 20 cm from the end of a 100 cm rod, 600 seconds after it started at 500 °C:

| Method | Timestep | Distance between nodes | Temperature | Error |
| --- | --- | --- | --- | --- |
| Analytical solution | | | 230.577 °C | |
| Crank-Nicolson | 100 s | 20 cm | 228.955 °C | 0.70% |
| Crank-Nicolson | 50 s | 20 cm | 229.318 °C | 0.55% |
| Crank-Nicolson | 100 s | 10 cm | 229.712 °C | 0.37% |
| Explicit | 100 s | 20 cm | 220.962 °C | 4.17% |
| Explicit | 50 s | 20 cm | 225.047 °C | 2.40% |
| Explicit | 100 s | 10 cm | -1995.657 °C | 965.51% |

The last row is the explicit method becoming unstable. Crank-Nicolson stays stable with the same settings.

## Built with

- **Language**: Python
- **Calculations**: NumPy and SciPy
- **Charts**: Matplotlib

## How the calculation works

1. The program divides the rod into evenly spaced nodes and the time into equal timesteps. It already knows the temperature of every node at the start, and the ends always stay at 0 °C.
2. For the next timestep, it sets up one equation for each node between the ends. The equation connects the node to its neighbours, both now and one timestep later.
3. Together, the equations form a tridiagonal matrix. SciPy solves it, which gives all the new temperatures at once.
4. The new temperatures are the starting point for the next timestep. This repeats until the time is up.

## Run it on your computer

You need a recent version of [Python](https://www.python.org/downloads/). I've only tested it on Windows 11 with Python 3.13.

### 1. Install the packages

Download this project with **Code** > **Download ZIP**, unzip it and open a terminal in its folder:

```bash
cd solver
python -m pip install -r requirements.txt
```

You only need to do this the first time.

### 2. Run it

```bash
python cranknicolson.py
```

The first chart opens in its own window. Close it to see the second one.

## Settings

They're at the bottom of `solver/cranknicolson.py`:

| Setting | Default | What it does |
| --- | --- | --- |
| `deltat` | `10` | Timestep in seconds |
| `deltax` | `20` | Distance between the nodes in cm |
| `t` | `60` | Total time in seconds |
| `d` | `100` | Length of the rod in cm |
| `constant_initial` | `False` | `True` starts the whole rod at 500 °C, `False` uses the curve |

`deltat` has to divide `t` evenly, and `deltax` has to divide `d` evenly and fit into it at least three times.

For the picture at the top I used `deltax = 5`, `t = 600` and `constant_initial = True`.

## Good to know

- The default settings are quick but not very accurate. After 60 seconds, the temperature at 20 cm is 4.83% too low. With `deltax = 10` it's 1.68% too low.
- If you make `deltax` very small, make `deltat` smaller too. With `deltat = 10`, the temperatures next to the ends start going up and down once `deltax` is 2 or less.
- The second chart always shows the first node after the end of the rod, so its location changes with `deltax`.
- The program only uses the Crank-Nicolson method. The code for the explicit method and the analytical solution in the report isn't included.
- To try another material, change `kappa` at the top of `solver/cranknicolson.py`. It's the thermal diffusivity in cm²/s, and I used 0.835.

## Folders

```
solver/
  cranknicolson.py    Calculation, charts and settings
  node.py             One point in the rod at one moment
  requirements.txt    Packages the program needs
docs/report/          The report, as a Word document
docs/screenshots/     Pictures used in this file
```

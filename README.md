# Lattice-Boltzmann Wind Tunnel

An interactive 2D lattice-Boltzmann fluid simulation ("wind tunnel") in Python 3, with a
swappable obstacle, live controls, and real-time drag/lift measurement.

![Screenshot of the simulation running, showing the vorticity view, tracer particles, drag/lift history, and controls](Screenshot.png)

This started as a Python 3 port of Daniel V. Schroeder's classic
[`LatticeBoltzmannDemo.py`](http://physics.weber.edu/schroeder/fluids) and grew into a much more
interactive tool — see [Credits](#credits) below.

## Features

- **Swappable obstacle** — pick from a few built-in shapes (line, circle, square, twin
  cylinders) in the source, or click **Load PNG...** to load any black-and-white image as the
  obstacle. It's resized to fit the lattice and the simulation resets automatically.
- **Live controls** — sliders for inflow speed, viscosity, and tracer particle count, plus a
  **Reset** button to snap back to steady flow without restarting the script.
- **Two color views** — toggle between **vorticity (curl)** and **pressure** (proportional to
  fluid density) with the **View** button.
- **Tracer particles** — massless particles carried along by the flow, recycled at the outlet
  or when they hit the obstacle.
- **Drag/lift measurement** — computed live via the momentum-exchange method (summing momentum
  transferred at every fluid-solid bounce-back link), shown as a scrolling history plot with a
  moving average.

## Requirements

- Python 3
- [numpy](https://numpy.org/)
- [matplotlib](https://matplotlib.org/)
- [Pillow](https://python-pillow.org/) (for loading barrier images)
- `tkinter` (for the "Load PNG..." file picker — included with most standard Python installs)

```
pip install numpy matplotlib Pillow
```

## Running it

```
python LatticeBoltzmannDemo_py3.py
```

A window opens showing the flow field with the default obstacle. Drag the sliders while it's
running to see the effect on the flow, or load your own obstacle image.

### Choosing a built-in obstacle shape

Near the top of `LatticeBoltzmannDemo_py3.py`, under `# --- Choose ONE barrier shape below ---`,
uncomment one of the provided shapes (or leave the PNG-loading option active) and re-run.

### Notes on obstacle images

- Black pixels become solid; the image is stretched to fit the lattice, so use an image with
  roughly the same aspect ratio as the lattice (`width`/`height` near the top of the script) to
  avoid distortion.
- Keep obstacles a reasonable distance from the domain edges. The top/bottom and left/right
  boundaries aren't solid walls — they use periodic/inflow boundary conditions — so a shape that
  touches or nearly touches an edge can produce visual artifacts or, if it blocks too much of the
  channel, numerical instability. Raising the viscosity slider helps if you want a larger obstacle.

## Credits

The lattice-Boltzmann method, the original "wind tunnel" demo design, and the original code are
by **Daniel V. Schroeder** (Weber State University) — see his site for the original Python 2
version and other related fluid-dynamics materials: http://physics.weber.edu/schroeder/fluids

His original credits, carried over unchanged: the wind tunnel entry/exit conditions are inspired
by [Graham Pullan's code](http://www.many-core.group.cam.ac.uk/projects/LBdemo.shtml), with
additional inspiration from [Thomas Pohl's applet](http://thomas-pohl.info/work/lba.html). Other
portions are based on
[Wagner](http://www.ndsu.edu/physics/people/faculty/wagner/lattice_boltzmann_codes/) and
[Gonsalves](http://www.physics.buffalo.edu/phy411-506-2004/index.html) (code adapted from
[Succi's textbook](http://global.oup.com/academic/product/the-lattice-boltzmann-equation-9780199679249)).

See the header of `LatticeBoltzmannDemo_py3.py` for the full original license text and a
complete list of what was changed for this Python 3, interactive version.

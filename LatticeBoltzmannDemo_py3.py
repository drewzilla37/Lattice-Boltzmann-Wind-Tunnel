# LatticeBoltzmannDemo_py3.py:  a two-dimensional lattice-Boltzmann "wind tunnel" simulation
# Uses numpy to speed up all array handling.
# Uses matplotlib to plot and animate the curl (or, optionally, the pressure) of the
# macroscopic velocity field, with an obstacle you can swap out for any black-and-white image.
#
# ORIGINAL WORK AND CREDIT:
# This script started out as LatticeBoltzmannDemo.py, written for Python 2 by
# Daniel V. Schroeder (Weber State University) -- see his site for the original and
# other related fluid-dynamics materials: http://physics.weber.edu/schroeder/fluids
# All credit for the underlying lattice-Boltzmann method and the original "wind tunnel"
# demo design belongs to him and the sources he in turn credits (listed below, under
# "Credits", exactly as in his original header -- Graham Pullan, Thomas Pohl, Wagner,
# Gonsalves, and Succi's textbook). The copyright notice and permissive license below are
# his and are reproduced unchanged; see it for the exact terms this code is used under.
#
# WHAT CHANGED IN THIS FILE (on top of the original):
#   - Ported from Python 2 to Python 3: `print` statement -> `print()`, `time.clock()`
#     (removed in 3.8+) -> `time.perf_counter()`, and an integer-division fix for the
#     original barrier slice (`height/2` -> `height//2`).
#   - Added a menu of barrier shapes to choose from (line, circle, square, twin cylinders),
#     plus the ability to load any black-and-white image as the obstacle -- resized to fit
#     the lattice -- via a "Load PNG..." file-picker button that reloads and resets the sim.
#   - Added on-screen sliders for inflow speed, viscosity, and tracer particle count, a
#     Reset button, and a toggle between the original vorticity (curl) view and a pressure
#     (density) view.
#   - Added massless tracer particles that are advected through the flow field and recycled
#     when they reach the outlet or hit the barrier.
#   - Added live drag/lift force calculation on the obstacle (momentum-exchange method, i.e.
#     summing the momentum transferred at each fluid-solid bounce-back link), shown as a
#     scrolling history plot with a moving average.

# Copyright 2013, Daniel V. Schroeder (Weber State University) 2013

# Permission is hereby granted, free of charge, to any person obtaining a copy of
# this software and associated data and documentation (the "Software"), to deal in
# the Software without restriction, including without limitation the rights to
# use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
# of the Software, and to permit persons to whom the Software is furnished to do
# so, subject to the following conditions:

# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.

# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
# INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
# PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
# ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
# OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
# OTHER DEALINGS IN THE SOFTWARE.

# Except as contained in this notice, the name of the author shall not be used in
# advertising or otherwise to promote the sale, use or other dealings in this
# Software without prior written authorization.

# Credits (as given by Daniel V. Schroeder in the original LatticeBoltzmannDemo.py):
# The "wind tunnel" entry/exit conditions are inspired by Graham Pullan's code
# (http://www.many-core.group.cam.ac.uk/projects/LBdemo.shtml).  Additional inspiration from
# Thomas Pohl's applet (http://thomas-pohl.info/work/lba.html).  Other portions of code are based
# on Wagner (http://www.ndsu.edu/physics/people/faculty/wagner/lattice_boltzmann_codes/) and
# Gonsalves (http://www.physics.buffalo.edu/phy411-506-2004/index.html; code adapted from Succi,
# http://global.oup.com/academic/product/the-lattice-boltzmann-equation-9780199679249).

# For related materials see http://physics.weber.edu/schroeder/fluids

import numpy, time, matplotlib.pyplot, matplotlib.animation, matplotlib.widgets
import PIL.Image												# only needed for the image-based barrier option
import tkinter, tkinter.filedialog								# only needed for the "Load PNG..." file picker

# Load a barrier mask from an image: pixels darker than `threshold` become barrier cells.
# The image is resized to exactly (width, height) -- i.e. matched to the shape of the lattice --
# and flipped vertically, since image row 0 is the top but imshow(origin='lower') puts row 0 at the bottom.
def barrierFromImage(path, height, width, threshold=128):
	image = PIL.Image.open(path).convert('L').resize((width, height))
	mask = numpy.array(image) < threshold
	return numpy.flipud(mask)

# Define constants:
height = 100						# lattice dimensions
width = 250
viscosity = 0.01					# fluid viscosity
omega = 1 / (3*viscosity + 0.5)		# "relaxation" parameter
u0 = 0.1							# initial and in-flow speed
four9ths = 4.0/9.0					# abbreviations for lattice-Boltzmann weight factors
one9th   = 1.0/9.0
one36th  = 1.0/36.0
performanceData = False				# set to True if performance data is desired
dragForce = 0.0						# updated by stream() each step; see the momentum-exchange code there
liftForce = 0.0

# Initialize (or reset) all the arrays to steady rightward flow, using the current u0:
def initializeFluid():
	global n0, nN, nS, nE, nW, nNE, nSE, nNW, nSW, rho, ux, uy
	n0 = four9ths * (numpy.ones((height,width)) - 1.5*u0**2)	# particle densities along 9 directions
	nN = one9th * (numpy.ones((height,width)) - 1.5*u0**2)
	nS = one9th * (numpy.ones((height,width)) - 1.5*u0**2)
	nE = one9th * (numpy.ones((height,width)) + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nW = one9th * (numpy.ones((height,width)) - 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nNE = one36th * (numpy.ones((height,width)) + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nSE = one36th * (numpy.ones((height,width)) + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nNW = one36th * (numpy.ones((height,width)) - 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nSW = one36th * (numpy.ones((height,width)) - 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	rho = n0 + nN + nS + nE + nW + nNE + nSE + nNW + nSW		# macroscopic density
	ux = (nE + nNE + nSE - nW - nNW - nSW) / rho				# macroscopic x velocity
	uy = (nN + nNE + nNW - nS - nSE - nSW) / rho				# macroscopic y velocity
initializeFluid()

# Initialize barriers:
barrier = numpy.zeros((height,width), bool)					# True wherever there's a barrier
yy, xx = numpy.meshgrid(numpy.arange(height), numpy.arange(width), indexing='ij')	# used by the circular shapes below

# --- Choose ONE barrier shape below (comment/uncomment as desired) ---

# 1) Simple linear barrier (original demo):
#barrier[(height//2)-8:(height//2)+8, height//2] = True

# 2) Circular cylinder (classic von Karman vortex street):
# cylinderRadius = 8
# cylinderCenterY, cylinderCenterX = height//2, height//2			# same x as the old barrier
# barrier[(yy-cylinderCenterY)**2 + (xx-cylinderCenterX)**2 <= cylinderRadius**2] = True

# 3) Square/rectangular block:
#barrier[(height//2)-8:(height//2)+8, (width//4)-8:(width//4)+8] = True

# 4) Two cylinders, side by side (stacked), with a small gap between them:
# twinCylinderRadius = 6
# twinCylinderGap = 4										# gap between the two cylinders' edges
# twinCylinderX = height//2									# same x column as the other examples
# twinCylinderCenterYTop = (height//2) - (twinCylinderRadius + twinCylinderGap//2)
# twinCylinderCenterYBottom = (height//2) + (twinCylinderRadius + twinCylinderGap//2)
# barrier[(yy-twinCylinderCenterYTop)**2 + (xx-twinCylinderX)**2 <= twinCylinderRadius**2] = True
# barrier[(yy-twinCylinderCenterYBottom)**2 + (xx-twinCylinderX)**2 <= twinCylinderRadius**2] = True

# 5) Geometry loaded from a PNG (black pixels = barrier), resized to match the lattice shape.
# A sample barrier-original.png (a circle) is included alongside this script -- try it out:
barrier = barrierFromImage('barrier-original.png', height, width)

# Compute the barrier neighbor masks and the drag/lift "genuine surface link" masks (see notes
# below) from the current `barrier` array. Called at startup, and again whenever a new barrier
# shape is loaded (e.g. via the "Load PNG..." button), since all of this depends on its shape.
def rebuildBarrierMasks():
	global barrierN, barrierS, barrierE, barrierW, barrierNE, barrierNW, barrierSE, barrierSW
	global notBarrier, validSurfaceN, validSurfaceS, validSurfaceE, validSurfaceW
	global validSurfaceNE, validSurfaceNW, validSurfaceSE, validSurfaceSW
	barrierN = numpy.roll(barrier,  1, axis=0)					# sites just north of barriers
	barrierS = numpy.roll(barrier, -1, axis=0)					# sites just south of barriers
	barrierE = numpy.roll(barrier,  1, axis=1)					# etc.
	barrierW = numpy.roll(barrier, -1, axis=1)
	barrierNE = numpy.roll(barrierN,  1, axis=1)
	barrierNW = numpy.roll(barrierN, -1, axis=1)
	barrierSE = numpy.roll(barrierS,  1, axis=1)
	barrierSW = numpy.roll(barrierS, -1, axis=1)

	# For computing drag/lift via the momentum-exchange method, we need to know -- for each barrier
	# cell -- which of its 8 neighbors are *genuine* fluid cells (as opposed to more barrier, e.g. the
	# interior of a filled shape). Filled barriers have interior cells whose populations are physically
	# meaningless leftovers from streaming, not real fluid-solid contact, so they must be excluded or
	# the force sums come out wrong (verified by testing: includes them -> wrong sign/magnitude entirely).
	notBarrier = ~barrier
	validSurfaceN  = (numpy.roll(barrierN  & notBarrier, -1, axis=0))[barrier]
	validSurfaceS  = (numpy.roll(barrierS  & notBarrier,  1, axis=0))[barrier]
	validSurfaceE  = (numpy.roll(barrierE  & notBarrier, -1, axis=1))[barrier]
	validSurfaceW  = (numpy.roll(barrierW  & notBarrier,  1, axis=1))[barrier]
	validSurfaceNE = (numpy.roll(numpy.roll(barrierNE & notBarrier, -1, axis=0), -1, axis=1))[barrier]
	validSurfaceNW = (numpy.roll(numpy.roll(barrierNW & notBarrier, -1, axis=0),  1, axis=1))[barrier]
	validSurfaceSE = (numpy.roll(numpy.roll(barrierSE & notBarrier,  1, axis=0), -1, axis=1))[barrier]
	validSurfaceSW = (numpy.roll(numpy.roll(barrierSW & notBarrier,  1, axis=0),  1, axis=1))[barrier]
rebuildBarrierMasks()

# Move all particles by one step along their directions of motion (pbc):
def stream():
	global nN, nS, nE, nW, nNE, nNW, nSE, nSW, dragForce, liftForce
	nN  = numpy.roll(nN,   1, axis=0)	# axis 0 is north-south; + direction is north
	nNE = numpy.roll(nNE,  1, axis=0)
	nNW = numpy.roll(nNW,  1, axis=0)
	nS  = numpy.roll(nS,  -1, axis=0)
	nSE = numpy.roll(nSE, -1, axis=0)
	nSW = numpy.roll(nSW, -1, axis=0)
	nE  = numpy.roll(nE,   1, axis=1)	# axis 1 is east-west; + direction is east
	nNE = numpy.roll(nNE,  1, axis=1)
	nSE = numpy.roll(nSE,  1, axis=1)
	nW  = numpy.roll(nW,  -1, axis=1)
	nNW = numpy.roll(nNW, -1, axis=1)
	nSW = numpy.roll(nSW, -1, axis=1)
	# Capture the about-to-be-reflected populations at each barrier cell, before bounce-back
	# overwrites anything (needed for the force calculation below; see notes on the validSurface*
	# masks above for why this must be captured now rather than read back out afterwards).
	bN, bS, bE, bW = nN[barrier], nS[barrier], nE[barrier], nW[barrier]
	bNE, bNW, bSE, bSW = nNE[barrier], nNW[barrier], nSE[barrier], nSW[barrier]
	# Use tricky boolean arrays to handle barrier collisions (bounce-back):
	nN[barrierN] = bS
	nS[barrierS] = bN
	nE[barrierE] = bW
	nW[barrierW] = bE
	nNE[barrierNE] = bSW
	nNW[barrierNW] = bSE
	nSE[barrierSE] = bNW
	nSW[barrierSW] = bNE
	# Momentum-exchange method: the force on the object is the reaction (Newton's third law) to the
	# momentum each bounced population had just before reflecting. A population moving in direction
	# e_i that bounces back carries away momentum 2*f_i*e_i from the fluid, so the object gains the
	# opposite. Only genuine surface links count -- see validSurface* masks above.
	dragForce = 2*(bE[validSurfaceW].sum() + bNE[validSurfaceSW].sum() + bSE[validSurfaceNW].sum()
					- bW[validSurfaceE].sum() - bNW[validSurfaceSE].sum() - bSW[validSurfaceNE].sum())
	liftForce = 2*(bN[validSurfaceS].sum() + bNE[validSurfaceSW].sum() + bNW[validSurfaceSE].sum()
					- bS[validSurfaceN].sum() - bSE[validSurfaceNW].sum() - bSW[validSurfaceNE].sum())

# Collide particles within each cell to redistribute velocities (could be optimized a little more):
def collide():
	global rho, ux, uy, n0, nN, nS, nE, nW, nNE, nNW, nSE, nSW
	rho = n0 + nN + nS + nE + nW + nNE + nSE + nNW + nSW
	ux = (nE + nNE + nSE - nW - nNW - nSW) / rho
	uy = (nN + nNE + nNW - nS - nSE - nSW) / rho
	ux2 = ux * ux				# pre-compute terms used repeatedly...
	uy2 = uy * uy
	u2 = ux2 + uy2
	omu215 = 1 - 1.5*u2			# "one minus u2 times 1.5"
	uxuy = ux * uy
	n0 = (1-omega)*n0 + omega * four9ths * rho * omu215
	nN = (1-omega)*nN + omega * one9th * rho * (omu215 + 3*uy + 4.5*uy2)
	nS = (1-omega)*nS + omega * one9th * rho * (omu215 - 3*uy + 4.5*uy2)
	nE = (1-omega)*nE + omega * one9th * rho * (omu215 + 3*ux + 4.5*ux2)
	nW = (1-omega)*nW + omega * one9th * rho * (omu215 - 3*ux + 4.5*ux2)
	nNE = (1-omega)*nNE + omega * one36th * rho * (omu215 + 3*(ux+uy) + 4.5*(u2+2*uxuy))
	nNW = (1-omega)*nNW + omega * one36th * rho * (omu215 + 3*(-ux+uy) + 4.5*(u2-2*uxuy))
	nSE = (1-omega)*nSE + omega * one36th * rho * (omu215 + 3*(ux-uy) + 4.5*(u2-2*uxuy))
	nSW = (1-omega)*nSW + omega * one36th * rho * (omu215 + 3*(-ux-uy) + 4.5*(u2+2*uxuy))
	# Force steady rightward flow at ends (no need to set 0, N, and S components):
	nE[:,0] = one9th * (1 + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nW[:,0] = one9th * (1 - 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nNE[:,0] = one36th * (1 + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nSE[:,0] = one36th * (1 + 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nNW[:,0] = one36th * (1 - 3*u0 + 4.5*u0**2 - 1.5*u0**2)
	nSW[:,0] = one36th * (1 - 3*u0 + 4.5*u0**2 - 1.5*u0**2)

# Compute curl of the macroscopic velocity field:
def curl(ux, uy):
	return numpy.roll(uy,-1,axis=1) - numpy.roll(uy,1,axis=1) - numpy.roll(ux,-1,axis=0) + numpy.roll(ux,1,axis=0)

# What the color plot shows: vorticity (curl) or pressure (proportional to density, rho).
# Curl uses a fixed color range (it's normally small and consistent). Pressure deviations
# (rho-1) vary a lot depending on obstacle size/speed -- e.g. a large blockage can create a
# +/-0.25 pressure difference between the upstream and downstream sides -- so its range is
# recomputed from the data each time (vlim: None means "autoscale").
displayModes = {
	'curl':     {'title': 'Vorticity (curl)',     'vlim': 0.1,  'field': lambda: curl(ux, uy)},
	'pressure': {'title': 'Pressure (∝ density)', 'vlim': None, 'field': lambda: rho - 1.0},
}
displayModeOrder = ['curl', 'pressure']
displayMode = displayModeOrder[0]

# Push the current mode's field into fluidImage, auto-scaling the color range if the mode calls for it:
def updateFluidDisplay():
	mode = displayModes[displayMode]
	data = mode['field']()
	fluidImage.set_array(data)
	vlim = mode['vlim']
	if vlim is None:
		vlim = max(float(numpy.percentile(numpy.abs(data), 99.5)), 1e-6)
	fluidImage.set_clim(-vlim, vlim)

# Massless tracer particles, carried along by the local fluid velocity.
tracerCount = 30

def spawnTracers(indices):
	# (Re)spawn the given tracer indices at the inlet, at a random height that isn't inside a barrier.
	for i in indices:
		y = numpy.random.uniform(1, height-2)
		while barrier[int(y), 0]:
			y = numpy.random.uniform(1, height-2)
		tracerX[i] = 0
		tracerY[i] = y

tracerX = numpy.zeros(tracerCount)
tracerY = numpy.zeros(tracerCount)
spawnTracers(range(tracerCount))

# Advect the tracers by one step using the current velocity field (nearest-cell sampling):
def advectTracers():
	ix = numpy.clip(tracerX.astype(int), 0, width-1)
	iy = tracerY.astype(int) % height
	tracerX[:] = tracerX + ux[iy, ix]
	tracerY[:] = (tracerY + uy[iy, ix]) % height			# periodic in y, matching the fluid itself
	ix = numpy.clip(tracerX.astype(int), 0, width-1)
	iy = tracerY.astype(int) % height
	reachedOutlet = tracerX >= width-1
	hitBarrier = barrier[iy, ix]
	respawn = numpy.nonzero(reachedOutlet | hitBarrier)[0]
	if len(respawn):
		spawnTracers(respawn)

# Rolling history of the drag/lift force on the object (computed by stream(), momentum-exchange method):
HISTORY_LENGTH = 200
dragHistory = numpy.zeros(HISTORY_LENGTH)
liftHistory = numpy.zeros(HISTORY_LENGTH)

# Trailing (causal) moving average of a history buffer -- uses a shrinking window for the first
# few samples (e.g. the average of just 1 sample, then 2, ...) so it's defined from the start
# rather than being biased toward zero by phantom "future" padding.
MOVING_AVERAGE_WINDOW = 200
def movingAverage(data, window):
	cumsum = numpy.cumsum(numpy.insert(data, 0, 0.0))
	result = numpy.empty_like(data)
	result[window-1:] = (cumsum[window:] - cumsum[:-window]) / window
	for i in range(window-1):
		result[i] = data[:i+1].mean()
	return result

# Here comes the graphics and animation...
theFig = matplotlib.pyplot.figure(figsize=(8,6.6))
plotAxes = theFig.add_axes([0.08, 0.52, 0.88, 0.42])		# main simulation view
plotAxes.set_title(displayModes[displayMode]['title'])
fluidImage = plotAxes.imshow(displayModes[displayMode]['field'](), origin='lower',
									norm=matplotlib.pyplot.Normalize(-displayModes[displayMode]['vlim'], displayModes[displayMode]['vlim']),
									cmap=matplotlib.pyplot.get_cmap('jet'), interpolation='none')
		# See http://www.loria.fr/~rougier/teaching/matplotlib/#colormaps for other cmap options
bImageArray = numpy.zeros((height, width, 4), numpy.uint8)	# an RGBA image
bImageArray[barrier,3] = 255								# set alpha=255 only at barrier sites
barrierImage = plotAxes.imshow(bImageArray, origin='lower', interpolation='none')

# Tracer particles, carried along by the flow:
tracerScatter = plotAxes.scatter(tracerX, tracerY, s=3, c='white', edgecolors='black', linewidths=0.3, animated=True)

# Live drag/lift history plot (force on the object, in lattice units).
# Raw per-frame values are shown faint/thin (noisy); the moving average is bold on top.
historyAxes = theFig.add_axes([0.10, 0.335, 0.84, 0.15])
historyAxes.axhline(0, color='gray', linewidth=0.6, zorder=0)
dragLine, = historyAxes.plot(numpy.arange(HISTORY_LENGTH), dragHistory, color='crimson', alpha=0.35, linewidth=1, animated=True)
liftLine, = historyAxes.plot(numpy.arange(HISTORY_LENGTH), liftHistory, color='steelblue', alpha=0.35, linewidth=1, animated=True)
dragAvgLine, = historyAxes.plot(numpy.arange(HISTORY_LENGTH), dragHistory, color='crimson', linewidth=1.6, label='Drag (avg)', animated=True)
liftAvgLine, = historyAxes.plot(numpy.arange(HISTORY_LENGTH), liftHistory, color='steelblue', linewidth=1.6, label='Lift (avg)', animated=True)
historyAxes.set_xlim(0, HISTORY_LENGTH-1)
historyAxes.set_ylim(-0.2, 0.2)
historyAxes.set_xticks([])
historyAxes.set_ylabel('Force', fontsize=9)
historyAxes.legend(loc='upper left', fontsize=8, ncol=2)
forceValueText = historyAxes.text(0.99, 0.95, '', transform=historyAxes.transAxes,
									ha='right', va='top', fontsize=8, animated=True)

# Sliders to adjust fluid velocity, viscosity, and tracer count while the simulation is running:
u0SliderAxes = theFig.add_axes([0.15, 0.245, 0.6, 0.028])
viscositySliderAxes = theFig.add_axes([0.15, 0.185, 0.6, 0.028])
tracerCountSliderAxes = theFig.add_axes([0.15, 0.125, 0.6, 0.028])
u0Slider = matplotlib.widgets.Slider(u0SliderAxes, 'Inflow speed', 0.0, 0.3, valinit=u0)
viscositySlider = matplotlib.widgets.Slider(viscositySliderAxes, 'Viscosity', 0.005, 0.2, valinit=viscosity)
tracerCountSlider = matplotlib.widgets.Slider(tracerCountSliderAxes, 'Tracers', 0, 300, valinit=tracerCount, valstep=1)

def updateU0(val):
	global u0
	u0 = val
def updateViscosity(val):
	global viscosity, omega
	viscosity = val
	omega = 1 / (3*viscosity + 0.5)
def updateTracerCount(val):
	global tracerCount, tracerX, tracerY
	newCount = int(val)
	if newCount > tracerCount:
		tracerX = numpy.concatenate([tracerX, numpy.zeros(newCount - tracerCount)])
		tracerY = numpy.concatenate([tracerY, numpy.zeros(newCount - tracerCount)])
		spawnTracers(range(tracerCount, newCount))
	elif newCount < tracerCount:
		tracerX = tracerX[:newCount]
		tracerY = tracerY[:newCount]
	tracerCount = newCount
	tracerScatter.set_offsets(numpy.column_stack((tracerX, tracerY)))
u0Slider.on_changed(updateU0)
viscositySlider.on_changed(updateViscosity)
tracerCountSlider.on_changed(updateTracerCount)

# Button to reset the simulation back to steady rightward flow (keeps the current
# slider settings and barrier geometry -- just re-initializes the particle densities):
# Placed on its own row below the sliders so it never overlaps their value readouts.
resetButtonAxes = theFig.add_axes([0.62, 0.03, 0.24, 0.045])
resetButton = matplotlib.widgets.Button(resetButtonAxes, 'Reset')

# Button to toggle what the color plot shows (vorticity vs. pressure):
viewToggleButtonAxes = theFig.add_axes([0.34, 0.03, 0.24, 0.045])
viewToggleButton = matplotlib.widgets.Button(viewToggleButtonAxes, 'View: ' + displayModes[displayMode]['title'])

# Button to load a new barrier shape from an image file (black pixels = obstacle), resets the sim:
loadPngButtonAxes = theFig.add_axes([0.06, 0.03, 0.24, 0.045])
loadPngButton = matplotlib.widgets.Button(loadPngButtonAxes, 'Load PNG...')

def toggleDisplayMode(event):
	global displayMode
	displayMode = displayModeOrder[(displayModeOrder.index(displayMode) + 1) % len(displayModeOrder)]
	mode = displayModes[displayMode]
	viewToggleButton.label.set_text('View: ' + mode['title'])
	plotAxes.set_title(mode['title'])
	updateFluidDisplay()
	theFig.canvas.draw()
viewToggleButton.on_clicked(toggleDisplayMode)

def resetSimulation(event):
	initializeFluid()
	spawnTracers(range(tracerCount))
	updateFluidDisplay()
	tracerScatter.set_offsets(numpy.column_stack((tracerX, tracerY)))
	dragHistory[:] = 0
	liftHistory[:] = 0
	dragLine.set_ydata(dragHistory)
	liftLine.set_ydata(liftHistory)
	dragAvgLine.set_ydata(dragHistory)
	liftAvgLine.set_ydata(liftHistory)
	historyAxes.set_ylim(-0.2, 0.2)
	forceValueText.set_text('')
	theFig.canvas.draw()
resetButton.on_clicked(resetSimulation)

def loadBarrierFromDialog(event):
	global barrier, bImageArray
	dialogRoot = tkinter.Tk()
	dialogRoot.withdraw()					# hide the empty root window; only the file dialog itself is needed
	path = tkinter.filedialog.askopenfilename(
		title='Select a barrier image (black pixels = obstacle)',
		filetypes=[('Image files', '*.png *.jpg *.jpeg *.bmp *.gif'), ('All files', '*.*')])
	dialogRoot.destroy()
	if not path:
		return							# user cancelled
	try:
		newBarrier = barrierFromImage(path, height, width)
	except Exception as error:
		print('Could not load barrier image:', error)
		return
	barrier = newBarrier
	rebuildBarrierMasks()
	bImageArray = numpy.zeros((height, width, 4), numpy.uint8)
	bImageArray[barrier, 3] = 255
	barrierImage.set_array(bImageArray)
	resetSimulation(event)
loadPngButton.on_clicked(loadBarrierFromDialog)

STEPS_PER_FRAME = 20						# adjust number of steps for smooth animation
PERFORMANCE_REPORT_EVERY_FRAMES = 10		# only used when performanceData is True, below

# Function called for each successive animation frame:
startTime = time.perf_counter()
#frameList = open('frameList.txt','w')		# file containing list of images (to make movie)
def nextFrame(arg):							# (arg is the frame number, which we don't need)
	global startTime
	if performanceData and arg > 0 and arg % PERFORMANCE_REPORT_EVERY_FRAMES == 0:
		endTime = time.perf_counter()
		print("%1.1f" % (PERFORMANCE_REPORT_EVERY_FRAMES*STEPS_PER_FRAME/(endTime-startTime)), 'steps per second')
		startTime = endTime
	#frameName = "frame%04d.png" % arg
	#matplotlib.pyplot.savefig(frameName)
	#frameList.write(frameName + '\n')
	dragSum = 0.0
	liftSum = 0.0
	for step in range(STEPS_PER_FRAME):
		stream()
		collide()
		advectTracers()
		dragSum += dragForce
		liftSum += liftForce
	updateFluidDisplay()
	tracerScatter.set_offsets(numpy.column_stack((tracerX, tracerY)))

	# Roll the drag/lift history by one sample (one per rendered frame, averaged over its sub-steps):
	dragHistory[:-1] = dragHistory[1:]; dragHistory[-1] = dragSum / STEPS_PER_FRAME
	liftHistory[:-1] = liftHistory[1:]; liftHistory[-1] = liftSum / STEPS_PER_FRAME
	dragAvg = movingAverage(dragHistory, MOVING_AVERAGE_WINDOW)
	liftAvg = movingAverage(liftHistory, MOVING_AVERAGE_WINDOW)
	dragLine.set_ydata(dragHistory)
	liftLine.set_ydata(liftHistory)
	dragAvgLine.set_ydata(dragAvg)
	liftAvgLine.set_ydata(liftAvg)
	forceValueText.set_text('Drag: %.4f (avg %.4f)   Lift: %.4f (avg %.4f)'
								% (dragHistory[-1], dragAvg[-1], liftHistory[-1], liftAvg[-1]))

	# Only rescale (and force a full redraw) when the data actually outgrows the current
	# range -- rescaling on a fixed schedule instead causes the whole plot to visibly flash,
	# since it forces a full canvas draw that fights with the blit animation.
	currentMin, currentMax = historyAxes.get_ylim()
	dataMin = min(dragHistory.min(), liftHistory.min())
	dataMax = max(dragHistory.max(), liftHistory.max())
	if dataMin < currentMin or dataMax > currentMax:
		margin = max(0.1, 0.2 * max(abs(dataMin), abs(dataMax)))
		historyAxes.set_ylim(dataMin - margin, dataMax + margin)
		theFig.canvas.draw()
	return (fluidImage, barrierImage, tracerScatter, dragLine, liftLine, dragAvgLine, liftAvgLine, forceValueText)

animate = matplotlib.animation.FuncAnimation(theFig, nextFrame, interval=1, blit=True)
matplotlib.pyplot.show()

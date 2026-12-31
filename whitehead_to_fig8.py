from sage.all import arg, pi, real, imag, I, polygon, point, line, show, animate
import snappy, regina
import shaped_cusp2 as sc
import numpy as np
#This is needed because sage doesn't reimport modules automatically
import importlib
import draw_cusp as dc
import cmath
importlib.reload(sc)


"""
This is a copy of Shane's testing script to make the 
whitehead link to fig 8 animation. T
"""


#This is the iso sig for the whitehead link that's ready to be 
#combinatorially Dehn filled
iso_sig = 'gLALQbbcefffpurohqx'
boundary_component = 0

M = snappy.Manifold(iso_sig)
T = regina.Triangulation3(M)
shapes = M.tetrahedra_shapes(part='rect')
cusp = sc.ShapedCusp(T, boundary_component, shapes)

#'eLAkbccddhhnqw' is the resulting triangulation of the fig 8 eight
#Figuring out new shapes at the end
M1 = snappy.Manifold('eLAkbccddhhnqw')
T1 = regina.Triangulation3(M1)
figShapes = M1.tetrahedra_shapes(part = 'rect')
desiredCusp = sc.ShapedCusp(T1,boundary_component,figShapes)

"""
New shapes is the list of shape parameters that make the fig 8 knot
but is re indexed for the shaped cusp from the whitehead link
This reindexing was done by looking at the dual graph in regina. Since there are two more tet
in the whitehead link, 2 indices map to absurd shape parameters. 
"""
newShapes = [100000j] *len(shapes)
newShapes[2] = figShapes[3]
newShapes[3] = figShapes[2]
newShapes[4] = figShapes[1]
newShapes[5] = figShapes[0]


#Remove the tetrahedra adjacent to the cusp that's being filled
cusp.remove_tet(0)
cusp.remove_tet(1)

#Making the animation
N = 20
t = np.linspace(0,1, num = N)
shapes = np.array(shapes)
newShapes = np.array(newShapes)
intShapes = (1-t[:,None])*shapes + (t[:,None])*newShapes
frames = []
for frameShape in intShapes:
    cusp.set_shapes(frameShape)
    cusp.update_vertices()
    frames.append(cusp.draw())

anim = animate(frames, xmin=-3, xmax=3, ymin=-2, ymax=2)
anim.show(delay=15, iterations=3) 

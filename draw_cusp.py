import matplotlib 
matplotlib.use('TkAgg')
import matplotlib.pyplot as plt
import numpy as np
import regina, snappy
import shaped_cusp as sc
import cmath

def isBaseEdge(edge):
    """
    Comment me
    """
    return edge in ([0, 1], [1, 0], [2, 3], [3, 2])

def makeShapedCusp(iso_sig, boundary_component=0, triangles=25):
    """
    Main drawing function.
    iso_sig : string containing triangulation isomorphism signature.
    boundary_component : index of boundary component to draw, indexed by Regina
    """
    regina_tri = regina.Triangulation3.fromIsoSig(iso_sig)
    regina_tri.orient()
    snappy_tri = snappy.Manifold(regina_tri)
    shapes = snappy_tri.tetrahedra_shapes(part='rect')
    v = regina_tri.vertex(boundary_component)
    link = v.buildLink()
    cusp_embedding = v.buildLinkInclusion()
    scusp = sc.ShapedCusp(iso_sig, boundary_component, cusp_embedding)

    # Matrices to translate between regina and shaped cusp type?
    regEdge_to_scEdge = np.zeros((link.size(), 3), dtype=int)
    scEdge_to_regEdge = np.zeros((link.size(), 3), dtype=int)
    regVert_to_scVert = np.zeros((link.size(), 3), dtype=int)
    scVert_to_regVert = np.zeros((link.size(), 3), dtype=int)

    for i in range(link.size()): # should probably just have initialization function take in size
        scusp.add_tri()
    for i in range(link.size()): # fill in matrices to translate between formats
        perm = cusp_embedding.facePerm(i)
        if perm.sign() == 1:
            regEdge_to_scEdge[i, :] = [2,0,1]
            scEdge_to_regEdge[i, :] = [1,2,0]
            regVert_to_scVert[i, :] = [0,2,1]
            scVert_to_regVert[i, :] = [0,2,1]
        if perm.sign() == -1:
            regEdge_to_scEdge[i, :] = [2,1,0]
            scEdge_to_regEdge[i, :] = [2,1,0]
            regVert_to_scVert[i, :] = [0,1,2]
            scVert_to_regVert[i, :] = [0,1,2]
    for tri in link.simplices():
        for i in range(3):
            thisIndex = tri.index()
            thisEdge = sc.edge_num_to_text(i)
            adjacentIndex = tri.adjacentSimplex(scEdge_to_regEdge[thisIndex, i]).index()
            adjacentEdge = sc.edge_num_to_text(regEdge_to_scEdge[adjacentIndex,tri.adjacentFacet(scEdge_to_regEdge[thisIndex,i])])
            scusp.glue_tris(thisIndex, adjacentIndex, thisEdge, adjacentEdge)
    for i in range(link.size()):
        toRegVert = scVert_to_regVert[i][:]
        toScVert = regVert_to_scVert[i][:]
        sourceTet = cusp_embedding.tetImage(i)
        perm = cusp_embedding.facePerm(i)
        sourceVert = perm[3] # the vertex number associated to this triangle
        aboveVert0 = -1
        for j in range(3):
            if isBaseEdge([sourceVert, perm[j]]):
                aboveVert0 = toScVert[j]
        scusp.setShape(i,aboveVert0, shapes[sourceTet])
    return scusp

def drawCusp(iso_sig, boundary_component=0, triangles=25):
    scusp = makeShapedCusp(iso_sig, boundary_component)
    scusp.draw(triangles)
    return

def drawFundamentalDomain(iso_sig, boundary_component=0, layers=0):
    scusp = makeShapedCusp(iso_sig, boundary_component)
    scusp.draw_fundamental_domain(layers)

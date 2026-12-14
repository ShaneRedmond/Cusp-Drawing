import matplotlib 
matplotlib.use('TkAgg')
import matplotlib.pyplot as plt
import numpy as np
import snappy
from collections import deque

# color palettes
neo_purple = ["#f72585","#b5179e","#7209b7","#560bad","#480ca8","#3a0ca3","#3f37c9","#4361ee","#4895ef","#6daaf2"]
boom_boom = ["#4d86a5","#cf0bf1","#12e2f1","#3e517a","#98da1f","#fc9f5b","#d60b2d","#c3c4e9","#9cc76d","#2dffdf"]
palette = boom_boom

facet_to_edge = {
    0: 2,  # facet 0 is 12 -> edge 2
    1: 1,  # facet 1 is 02 -> edge 1
    2: 0   # facet 2 is 01 -> edge 0
}

edge_to_facet = {
    2: 0,  # edge 2 is 12 -> facet 0 
    1: 1,  # edge 1 is 02 -> facet 1
    0: 2   # edge 0 is 01 -> facet 2
}

def drawTriangle(vertices, p, color='blue', alpha=0.5):
    x = vertices.real
    y = vertices.imag
    p.fill(x, y, color=color, alpha=alpha)

class ShapedCusp:
    def __init__(self, iso_sig, boundary_component, cusp_embedding):
        # cusp_embedding is a map from the cusp triangulation to the 3D triangulation (e.g. v.buildLinkInclusion())
        self.tris = []
        M = snappy.Manifold(iso_sig)
        cusp_shape = M.cusp_translations()[boundary_component]
        self.meridian = cusp_shape[0]
        self.longitude = cusp_shape[1]
        self.cusp_embedding = cusp_embedding
    def __str__(self):
        return_str = 'Shaped Cusp with ' + str(len(self.tris)) + ' triangles\n'
        for tri in self.tris:
            return_str += str(tri) + '\n'
        return return_str
    def cycle(self): # Cycle the indices of the triangles
        for tri in self.tris:
            tri.index = (tri.index - 1) % len(self.tris)
        firstTri = self.tris[0]
        for i in range(len(self.tris)-1):
            self.tris[i] = self.tris[i + 1]
        self.tris[-1] = firstTri
    def add_tri(self):
        self.tris.append( triangle(self))
    def glue_tris(self, tri1, tri2, edge1, edge2):
        self.tris[tri1].glue(self.tris[tri2], edge1, edge2)
        self.tris[tri2].glue(self.tris[tri1], edge2, edge1)
    def setShape(self, tri, vert, shape):
        self.tris[tri].set_shape(vert, shape)
    def compute_Verts(self, tri, edge, v0,v1):
        if edge == '01':
            return [v0,v1, tri.get_shape(0)*(v1-v0)+v0]
        elif edge == '02':
            return [v1,(v1-v0)*tri.get_shape(2)+v0, v0]
        elif edge == '12':
            return [(v1-v0)*tri.get_shape(1)+v0,v0, v1]
    def are_repeat_verts(self, verts, new_verts):
        return np.any(np.all(np.isclose(verts, new_verts, rtol=1e-8, atol=1e-10), axis=1))
    def get_vert_coords(self, verts, tri_index, edge):
        if edge == 0:
            return verts[0], verts[1]
        elif edge == 1:
            return verts[2], verts[0]
        elif edge == 2:
            return verts[1], verts[2]
    def draw_fundamental_domain(self, layers=0): # we should make this the primary drawing function i think
        if len(self.tris) == 0:
            raise ValueError('No triangles to draw')
         # Check all Tri's have shapes
        for tri in self.tris:
            if tri.shape == 0:
                raise ValueError('All triangles must have a shape before drawing')
            
        fig, ax = plt.subplots()
        verts = np.full((len(self.tris), 3), np.nan, dtype=np.complex128)
        verts[0][:] = [0, 1, self.tris[0].get_shape(0)]  # Initialize the first triangle's vertices
        computed = [0]*len(self.tris)
        computed[0] = 1
        while 0 in computed:
            for i in range(len(self.tris)):
                tri = self.tris[i]
                if computed[i] == 1:
                    for j in range(3):
                        other_index = tri.get_neighbor_index(j)
                        if other_index is not None and computed[other_index] == 0:
                                otherEdge = tri.other_edge[j]
                                j1,j2 = get_verts_from_edge_num(j)
                                v0 = verts[i][j1]
                                v1 = verts[i][j2]
                                verts[other_index][:] = self.compute_Verts(self.tris[other_index], otherEdge, v1, v0)
                                computed[other_index] = 1
        for i in range(len(self.tris)):
            triangleColor = palette[self.tris[i].tet]
            drawTriangle(verts[i], ax, color=triangleColor, alpha=0.7)
            # draw neighboring fundamental domains
            drawn = set()
            for m in range(-layers, layers + 1): # meridian
                for l in range(-layers, layers + 1): # longitude  
                    if (m, l) not in drawn:
                        drawTriangle(verts[i] +  l * self.longitude + m * self.meridian, ax, color=triangleColor, alpha=0.4)
                        drawn.add((m,l))
        ax.set_aspect('equal')
        plt.show()
    def draw(self, size):
            if len(self.tris) == 0:
                raise ValueError('No triangles to draw')
             # Check all Tri's have shapes
            for tri in self.tris:
                if tri.shape == 0:
                    raise ValueError('All triangles must have a shape before drawing')
    
                
            fig, ax = plt.subplots()
            comp_que = deque()
            computed = 0
            verts = np.full((size, 3), np.nan, dtype=np.complex128)
            firstTri = self.tris[0]
            verts[0][:] = [0,1,firstTri.get_shape(0)]
            computed += 1
            for i in range(3):
                if firstTri.get_neighbor_index(i) is not None:
                    v0,v1 = self.get_vert_coords(verts[0], 0, i)
                    comp_que.append([firstTri.get_neighbor_index(i), firstTri.other_edge[i], v1, v0])
            while computed < size:
                tri_index, source_edge, v0, v1 = comp_que.popleft()
                tri = self.tris[tri_index]
                new_verts = self.compute_Verts(tri, source_edge, v0, v1)
                if not self.are_repeat_verts(verts, new_verts):
                    verts[computed][:] = new_verts
                    computed += 1
                    for j in range(3):
                        if j != edge_text_to_num(source_edge) and tri.adj[j] is not None:
                            u0, u1 = self.get_vert_coords(verts[computed-1], tri_index, j)
                            comp_que.append([tri.get_neighbor_index(j), tri.other_edge[j], u1, u0])

            for i in range(size):
                theseVerts = verts[i]
                x = theseVerts.real
                y = theseVerts.imag
                ax.fill(x, y, color='blue', alpha=0.5)
            ax.set_aspect('equal')
            plt.show()                             
                              


class triangle: 
    def __init__(self, sc):
        self.adj = [None, None, None]
        self.other_edge = [None, None, None]
        self.shape = 0
        self.cusp = sc
        self.index = len(sc.tris) 
        self.tet = sc.cusp_embedding.tetImage(self.index)
    def __str__(self):
        string = str(self.index) + ": "
        if self.adj[0] is None:
            string += "None, "
        else:
            string += str(self.adj[0].index) + " (" + self.other_edge[0] + "), "
        if self.adj[1] is None:
            string += "None, "
        else:
            string += str(self.adj[1].index) + " (" + self.other_edge[1] + "), "
        if self.adj[2] is None:
            string += "None"
        else:
            string += str(self.adj[2].index) + " (" + self.other_edge[2] + ")"
        return string
    def get_adj(self, edge):
        if edge == '01':
            return [self.adj[0], self.other_edge[0]]
        elif edge == '02':
            return [self.adj[1], self.other_edge[1]]
        elif edge == '12':
            return [self.adj[2], self.other_edge[2]]
    def get_neighbors(self):
        return [self.adj[0], self.adj[1], self.adj[2]]
    def get_neighbor_index(self, neighbor):
            if self.adj[neighbor] is None:
                return None
            else:
                return self.adj[neighbor].index
    def glue(self, other, edge_self, edge_other):
        if edge_self == '01':
            self.adj[0] = other
            self.other_edge[0] = edge_other
        elif edge_self == '02':
            self.adj[1] = other
            self.other_edge[1] = edge_other
        elif edge_self == '12':
            self.adj[2] = other
            self.other_edge[2] = edge_other
    def set_shape(self, vert, shape):
        if vert ==0:
            self.shape = shape
        elif vert == 1:
            self.shape = (shape-1)/shape
        elif vert == 2:
            self.shape = 1/(1-shape)
    def get_shape(self, vert):
        if vert == 0:
            return self.shape
        elif vert == 1:
            return 1/(1-self.shape)
        elif vert == 2:
            return  (self.shape-1)/self.shape
    

def get_verts_from_edge_num(edge_num):
    if edge_num == 0:
        return 0,1
    elif edge_num == 1:
        return 2,0
    elif edge_num == 2:
        return 1,2
    else:
        raise ValueError("Invalid edge number")
    
def edge_num_to_text(edge_num):
    if edge_num == 0:
        return '01'
    elif edge_num == 1:
        return '02'
    elif edge_num == 2:
        return '12'
    else:
        raise ValueError("Invalid edge number")

def edge_text_to_num(edge_text):
    if edge_text == '01':
        return 0
    elif edge_text == '02':
        return 1
    elif edge_text == '12':
        return 2
    else:
        raise ValueError("Invalid edge text")


    
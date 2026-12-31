import snappy, regina
from sage.all import arg, pi, real, imag, I, polygon, point, line, show
import numpy as np

"""
 This file defines the ShapedCusp class, which stores a cusp triangulation along with its shape parameters and 
 an embedding into CC. The triangulation is stored as a spanning tree of the dual triangulation, and each triangle 
 stores its vertices in some embedding. The ShapedCusp class contains a draw() function.
"""

boom_boom = ["#4d86a5","#cf0bf1","#12e2f1","#3e517a","#98da1f","#fc9f5b","#d60b2d","#c3c4e9","#9cc76d","#2dffdf"]
default = ["red", "blue", "green", "magenta", "yellow", "orange", "cyan", "brown"]
PALETTE = default

def drawTriangle(vertices, color='blue', alpha=0.5, outline_color='white'):
	vs = [(real(v), imag(v)) for v in vertices]
	p = polygon(vs, fill=True, color=color, alpha=alpha)
	for i in range(len(vertices)):
		p += line([vs[i], vs[(i+1) % len(vertices)]], color=outline_color)
	return p

def shapeAtVertex(triangle, triangle_vertex, cusp_embedding, shape):
	"""
	Takes in a regina triangle object; the cusp embedding; an integer triangle_vertex = 0, 1, 2; and a shape.
	By SnapPy's convention, the shape is the shape at edge 01 in the tetrahedron.
	Returns shape parameter at that vertex of the triangle.
	"""
	# sigma is the permutation sending the cusp triangle to the tetrahedral face which sits opposite it
	sigma = cusp_embedding.facePerm(triangle.index())
	# so the edge of the 3D triangulation is sigma(3), sigma(triangle_vertex)
	edge = (sigma[3], sigma[triangle_vertex])
	match edge:
		case (0, 1) | (1, 0) | (2, 3) | (3, 2):
			return shape
		case (0, 2) | (2, 0) | (1, 3) | (3, 1):
			return 1 / (1 - shape)
		case (0, 3) | (3, 0) | (1, 2) | (2, 1):
			return (shape - 1) / shape
		case _:
			raise ValueError('Function shapeAtVertex() received input triangle_vertex not equal to 0, 1, or 2.')

def calculateNewVertices(old_Triangle, triangle_edge, new_triangle, cusp_embedding, shape):
	"""
	Return an ordered triple of complex numbers giving the vertices of the new triangle given:
	- old_Triangle : Triangle object
	- triangle_edge : integer of the edge gluing old_Triangle to new_triangle
	- new_triangle : a Regina triangle
	- cusp_embedding : from v.buildLinkInclusion()
	- shape : complex number giving shape of the 01 edge of the tetrahedron which new_triangle is from

	   (w * (c - a) + a)*______________c
						|            / |
						|          /   |
    new_triangle ---->	|        /     |
						|      /       | <---- old_Triangle
						|_w  /         |
						| |/           |
						|/_____________|
						a			    ov[te0]


	"""
	edge_perm = old_Triangle.regina_triangle.adjacentGluing(triangle_edge)
	s = edge_perm.sign()
	ov = old_Triangle.vertices

	# Need [ov[tet0], a, c] to be ordered clockwise.
	ov_is_counter_clockwise =  ((real(ov[1])-real(ov[0]))*(imag(ov[2])-imag(ov[0])) - (imag(ov[1])-imag(ov[0]))*(real(ov[2]) - real(ov[0])) > 0)   #(𝑥1−𝑥0)(𝑦2−𝑦0)−(𝑦1−𝑦0)(𝑥2−𝑥0) 
	if ov_is_counter_clockwise:
		te0, te1, te2 = triangle_edge, (triangle_edge - 1) % 3, (triangle_edge - 2) % 3
	else:
		te0, te1, te2 = triangle_edge, (triangle_edge + 1) % 3, (triangle_edge + 2) % 3
	a = ov[te1]
	c = ov[te2]

	new_vertices = [0,0,0]
	new_vertices[edge_perm[te1]] = a
	new_vertices[edge_perm[te2]] = c
	w = shapeAtVertex(new_triangle, edge_perm[te1], cusp_embedding, shape)
	new_vertices[edge_perm[te0]] = w * (c - a) + a
	return new_vertices

def buildDualSpanningTree(root_index, link, cusp_embedding, shapes):
	"""
	Builds a spanning tree for the dual of the cusp. Returns a list of all triangle objects created.
	Tree structure is stored implicitly in Triangle object.
	root_index : integer denoting index of triangle to be the root of BFS
	link : from v.buildLink()
	cusp_embedding : from v.buildLinkInclusion()
	shapes : list of complex shape parameters matching indexing of tetrahedra in triangulation
	"""
	first_tri = link.triangle(root_index)
	first_tet = cusp_embedding.tetImage(root_index)
	z = shapeAtVertex(first_tri, 0, cusp_embedding, shapes[first_tet])
	root = Triangle(first_tri, None, first_tet, shapes[first_tet], [0, 1, z])
	visited, searched = [first_tri], [] # regina triangles
	tris = [root]
	queue = [root]
	# BFS, result stored implicitly in Triangle objects
	while len(queue) > 0:
		current_tri = queue.pop(0)
		for i in range(3): # for each adjacent triangle
			adjacent_tri = current_tri.regina_triangle.adjacentTriangle(i)
			if adjacent_tri not in visited: # if we haven't seen it yet
				# Create new triangle object:
				adjacent_tet = cusp_embedding.tetImage(adjacent_tri.index())
				new_shape = shapes[adjacent_tet]
				new_vertices = calculateNewVertices(current_tri, i, adjacent_tri, cusp_embedding, new_shape)
				new_tri = Triangle(adjacent_tri, current_tri, adjacent_tet, new_shape, new_vertices)
				tris.append(new_tri)

				current_tri.add_child(new_tri)
				if adjacent_tri not in searched:
					queue.append(new_tri)
				visited.append(adjacent_tri)
		searched.append(current_tri.regina_triangle)
	return tris


class ShapedCusp: 
	def __init__(self, T, boundary_component, shapes, root_index=0):
		"""
		This class stores the geometry and combinatorics of a cusp. It carries a list of 
		triangles in the cusp triangulation, the 3D triangulation, its embedding into the 
		3D triangulation, and a list of shape parameters. Geometric information is offloaded 
		to the Triangle class.
			T : oriented Regina triangulation of a 3-manifold
			boundary_component : integer index of boundary component in T
			shapes : list of shape parameters, indexing matches tetrahedra indexing of T
			root_index : index of tetrahedron that will be the root of the BFS
		"""
		v = T.vertex(boundary_component)
		self.link = v.buildLink()
		cusp_embedding = v.buildLinkInclusion()

		self.triangles = buildDualSpanningTree(root_index, self.link, cusp_embedding, shapes)
		self.three_dimensional_triangulation = T
		self.boundary_component = boundary_component
		self.shapes = shapes 
		self.cusp_embedding = cusp_embedding
		self.size = self.link.size() # number of triangles in cusp triangulation
	def __str__(self):
		s = f'Shaped Cusp with {self.size} triangles:\n'
		for tri in self.triangles:
			s += str(tri) + '\n'
		return s

	def draw(self, layers=0):
		cusp = drawTriangle([0,0,0])
		for tri in self.triangles:
			cusp += drawTriangle(tri.vertices, color=PALETTE[tri.tet % len(PALETTE)])
		return cusp
	def get_vertices(self):
		return [tri.vertices for tri in self.triangles]
	def get_vertices_regina_order(self):
		return [tri.vertices for tri in sorted(self.triangles, key=lambda x: x.index)]
	def get_boundary_realizations(self):
		"""
		RETURNS
		a triangle and vertex index (in regina's indexing) that is realized at least 3 times. 
		Also returns the realization of the vertex in the fundamental domain
		"""
		for tri in self.triangles:
			if len(tri.children) <2:
				for i in range(3):
					realizations = self.get_realizations(tri, i)
					if len(realizations)>2:
						return [tri.index, i, realizations]
		raise ValueError("No vertex was found with more than 2 realizations")
	def get_realizations(self, tri, vertIndex):
		""""
		TAKES
		tri is a the regina triangle object
		vertIndex is an int representing the local vert index

		RETURNS 
		a list of complex numbers. These are the realizations of the vertex
		"""
		v = tri.regina_triangle.vertex(vertIndex)
		vertCoords = self.get_vertices_regina_order()
		
		vert_link = []
		for emb in v.embeddings():
			vert_link.append([emb.simplex().index(), emb.vertices()[0]])
	
		# the complex coordinates of the realizations of v
		v_realizations = [vertCoords[thisTri][thisVert] for thisTri, thisVert in vert_link]
	
		# Take the unique realizations of v
		v_realizations_unique = unique_with_tolerance(v_realizations)

		return v_realizations_unique
	def update_vertices(self):
		root = self.triangles[0]
		reg_index_of_root = self.cusp_embedding.tetImage(root.index)
		z = shapeAtVertex(root.regina_triangle, 0, self.cusp_embedding, self.shapes[reg_index_of_root])
		root.vertices = [0,1,z]
		queue = []
		for child in root.children:
			queue.append(child)
		while len(queue) > 0:
			thisTri = queue.pop(0)
			thisTetIndex = thisTri.tet
			parent = thisTri.parent
			parent_edge = get_glued_edge(parent.regina_triangle, thisTri.regina_triangle)
			thisTri.vertices = calculateNewVertices(parent, parent_edge, thisTri.regina_triangle, self.cusp_embedding, self.shapes[thisTetIndex])

			#Add Children
			for child in thisTri.children:
				queue.append(child)
	def set_shapes(self, newShapes):
		if len(self.shapes) != len(newShapes):
			raise ValueError("New shape array is of the incorrect dimension")
		self.shapes = newShapes
	def cycle(self, depth):
			"""
			Used to change the root of the spanning tree. Not every triangle is a valid root. 
			The face perm must have negative sign. Otherwise, you're viewing the torus
			from the wrong side and the shape parameters aren't accurate. Shape parameters, by construction,
			assume you are looking from an external perspective, not from within the manifold. 
			"""
			if depth <= 0:
				raise ValueError("Depth Must be Positive")
			oldTris = self.triangles
			newRootsFound = 0
			guess = 1
			while  newRootsFound < depth:
				if guess > len(oldTris)-1:
					if guess == 1:
						print("Unable to cycle, only one valid root")
					else:
						print("Depth was larger than valid roots, no changes were made")
					return
				perm = self.cusp_embedding.facePerm(oldTris[guess].regina_triangle.index())
				if perm.sign() == -1:
					newRootsFound +=1
					if newRootsFound == depth:
						newroot = guess
				guess += 1
			for tri in self.triangles:
				tri.parent = None
				tri.children = []
			oldReg = [tri.regina_triangle for tri in oldTris]
			newTris = [oldTris[newroot]]
			queue = [oldTris[newroot]]
			seen = [oldTris[newroot].regina_triangle]
			while len(queue)>0:
				thisTri = queue.pop()
				for i in range(3):
					adjRegTri = thisTri.regina_triangle.adjacentTriangle(i)
					if adjRegTri not in seen and adjRegTri in oldReg:
						adjTri = oldTris[oldReg.index(adjRegTri)]
						queue.append(adjTri)
						seen.append(adjRegTri)
	
						thisTri.children.append(adjTri)
						adjTri.parent = thisTri
						newTris.append(adjTri)
			self.triangles = newTris
	def remove_tri(self,remove):
		"""
		Removes the ith triangle from shaped cusp. Regina triangulation is not changed at all.
		The spanning tree is recalculated. 
		The index is with respect to this shaped cusp, not the regina index
		"""
		if remove == 0:
			newroot = 1
		else:
			newroot = 0
		for tri in self.triangles:
			tri.parent = None
			tri.children = []
		oldTris = self.triangles
		oldReg = [tri.regina_triangle for tri in oldTris]
		newTris = [oldTris[newroot]]
		queue = [oldTris[newroot]]
		seen = [oldTris[remove].regina_triangle, oldTris[newroot].regina_triangle]
		while len(queue)>0:
			thisTri = queue.pop()
			for i in range(3):
				adjRegTri = thisTri.regina_triangle.adjacentTriangle(i)
				if adjRegTri not in seen and adjRegTri in oldReg:
					adjTri = oldTris[oldReg.index(adjRegTri)]
					queue.append(adjTri)
					seen.append(adjRegTri)

					thisTri.children.append(adjTri)
					adjTri.parent = thisTri
					newTris.append(adjTri)
		if len(oldTris) - len(newTris) !=1:
			raise ValueError("Something is wrong with removing a tri")
		self.triangles = newTris
	def remove_tet(self, tet_index):
		"""
		removes all triangles which correspond to the ith tetrahedra. The indexing is with
		respect to the regina triangulation.
		"""
		searchAgain = True
		while searchAgain:
			searchAgain = False
			for tri in self.triangles:
				if tri.tet == tet_index and searchAgain is False:
					searchAgain = True
					self.remove_tri(self.triangles.index(tri))

		
		



class Triangle:
	"""
	This class is structured like a linked tree. Each Triangle object stores its Regina
	triangle, its parent in the spanning tree (or None if it's the root), its children, 
	and vertices of an embedding dictated by the rooted spanning tree.
	"""
	def __init__(self, regina_triangle, parent, tet, shape, vertices):
		self.regina_triangle = regina_triangle
		self.index = regina_triangle.index()
		self.parent = parent
		self.children = []
		self.tet = tet
		self.shape = shape
		self.vertices = vertices

	def __str__(self):
		return f'Triangle {self.index} with parent {'Root' if self.parent == None else self.parent.index} and childen {str(list(map(lambda x : x.index, self.children)))}.'

	def add_child(self, child):
		self.children.append(child)

	


def draw(iso_sig, boundary_component=0):
	"""
	Simple function which draws a cusp triangulation given an isosig.
	"""
	M = snappy.Manifold(iso_sig)
	T = regina.Triangulation3(M)
	shapes = M.tetrahedra_shapes(part='rect')
	cusp = ShapedCusp(T, boundary_component, shapes)
	cusp_picture = cusp.draw()
	cusp_picture.show(axes=False, aspect_ratio=1)


def draw_cover(iso_sig, boundary_component=0, width=1, height=1):
	"""
	Draws a cover of a cusp triangulation given an isosig.
	"""
	M = snappy.Manifold(iso_sig)
	T = regina.Triangulation3(M)
	shapes = M.tetrahedra_shapes(part='rect')
	cusp = ShapedCusp(T, boundary_component, shapes)
	vertCoords = cusp.get_vertices_regina_order()
	realizations = cusp.get_boundary_realizations()[2]
	psuedo_meridian = realizations[1] - realizations[0]
	psuedo_longitude = realizations[2] - realizations[0]
	vertCoords = np.array(vertCoords)

	#The coordinates to be drawn.
	draw_coords = []
	for i in range(height):
		for j in range(width):
			for k in range(len(vertCoords)):
				draw_coords.append(vertCoords[k] + i * psuedo_longitude + j * psuedo_meridian)

	# Now draw the triangles.
	drawn_cusp = drawTriangle([0,0,0])
	for i in range(len(draw_coords)):
		drawn_cusp +=drawTriangle(draw_coords[i], color=PALETTE[cusp.triangles[i % cusp.size].tet])

	drawn_cusp.show(axes=True, aspect_ratio=1, figsize = 10)



def get_glued_edge(tri1, tri2):
	"""
	tri1 and tri2 - regina triangles
	Returns the index, relative to tri1, of the edge gluing tr1 and tr2 together. 
	Throws exception if they are not glued
	"""
	index = -1
	for i in range(3):
		if tri1.adjacentTriangle(i)== tri2:
			index = i
	if index < 0:
		raise ValueError("These triangles are not glued")
	else:
		return index
def unique_with_tolerance(lst, tol=1e-10):
	"""
	Returns a list of unique complex numbers in lst up to a tolerance.
	"""
	unique_lst = []
	for x in lst:
		if not any(abs(x - y) < tol for y in unique_lst):
			unique_lst.append(x)
	return unique_lst
	
import numpy as np
from scipy.spatial import KDTree, ConvexHull, Delaunay


def CoarsifyCloudXY( rd, XY ):
    """
    Sub-samples an array of (x,y) Cartesian coordinates so that points are at least rd distance apart.

    Parameters:
        XY (ndarray): An array of shape (N, 2) containing the (x, y) coordinates of N points.
        rd (float): The minimum distance between points in the sub-sampled array.

    Returns:
        ndarray: An array of shape (M, 2) containing the (x, y) coordinates of M points in the sub-sampled array.
    """
    # Convert the input array to a numpy array for convenience
    XY = np.asarray(XY)

    # Nothing to subsample if the input is empty: return 0 points and empty arrays
    # (before, `XY[0]` below raised an IndexError):
    if len(XY)==0:
        return 0, np.zeros((0,2)), np.zeros(0, dtype=int)

    # Initialize the output array with the first point from the input array.
    # Its index (0) is also stored in `idxKeep`, so that `idxKeep` matches `zXYss` exactly
    # (`XY[idxKeep] == zXYss` and `nss == len(zXYss)`). Before, index 0 was missing:
    zXYss   = [XY[0]]
    idxKeep = [0]
    # Iterate over the input array, adding points that are at least rd distance apart
    for i in range(1, len(XY)):
        # Check if the current point is at least rd distance away from all points in the output array
        if np.all(np.linalg.norm(XY[i] - np.asarray(zXYss), axis=1) >= rd):
            zXYss.append(XY[i])
            idxKeep.append(i)
    
    (nss,) = np.shape(idxKeep)
    return nss, np.asarray(zXYss), np.asarray(idxKeep, dtype=int)

##############################################################################


def get_quadrangular_mesh(XY):
    '''
    Builds all the candidate quadrangles obtained by merging each Delaunay triangle with one
    of its neighbor triangles (the two triangles share one edge).

    Parameters:
        XY (ndarray): shape (N,2), the (x,y) coordinates of N points.

    Returns:
        ndarray: shape (M,4,2), the (x,y) coordinates of the 4 vertices of each of the M quadrangles,
                 given in order around the quadrangle (so the quadrangle does not cross itself).

    WARNING: each pair of neighbor triangles gives one quadrangle, so a triangle can be part of up to
             3 quadrangles: the quadrangles OVERLAP, this is NOT a clean mesh!
             For a clean quad mesh, use `geomesh.Tri2Quad()` instead.
    '''
    tri = Delaunay(XY)
    simplices = tri.simplices
    quadrangles = []
    for i in range(len(simplices)):
        neighbors = tri.neighbors[i]
        for j in range(3):
            # In scipy's Delaunay, `neighbors[j]` is the triangle on the other side of the edge
            # that is OPPOSITE to vertex j of triangle i (-1 if there is none, at the border).
            # We only take `neighbors[j] > i`, so each pair of triangles is used only once:
            k = neighbors[j]
            if k != -1 and k > i:
                # The 3 vertices of triangle i: `va` is opposite to the shared edge, `vb,vc` are
                # the 2 ends of the shared edge:
                va = simplices[i, j]
                vb = simplices[i, (j+1)%3]
                vc = simplices[i, (j+2)%3]
                # The 4th vertex `vd`: the vertex of neighbor triangle k that is not on the shared edge
                # (before, a wrong mask (`!= i`) was used here, and the test with `find_simplex()`
                #  on index slices `XY[a:b+1]` was wrong and crashed, so it is removed):
                [vd] = [ v for v in simplices[k,:] if v not in (vb,vc) ]
                # Vertices in order around the quadrangle: va -> vb -> vd -> vc
                # (vd sits across the edge vb-vc from va, so it must come between vb and vc):
                quadrangles.append([XY[va], XY[vb], XY[vd], XY[vc]])
    return np.array(quadrangles)


def quadrangle_area(p1, p2, p3, p4):
    '''Compute the area of a quadrangle defined by four points in the Cartesian plane.

    Parameters:
        p1, p2, p3, p4 (tuple): The (x,y) coordinates of the four points.

    Returns:
        float: The area of the quadrangle.
    '''
    # Compute the vectors of the diagonals
    d1 = np.array(p3) - np.array(p1)
    d2 = np.array(p4) - np.array(p2)
    
    # Compute the cross product of the vectors
    cp = np.cross(d1, d2)
    
    # Compute the magnitude of the cross product
    return abs(cp) / 2




def get_quadrangles(XY, Aref):
    '''Find quadrangles with an area close to a reference area in an array of x,y cartesian coordinates.

    Parameters:
        XY (numpy.ndarray): An array of shape (N, 2) containing the x,y cartesian coordinates of N points.
        Aref (float): The reference area for the quadrangles.

    Returns:
        numpy.ndarray: An array of shape (M, 8) containing the x,y cartesian coordinates of the M quadrangles,
        where each quadrangle is specified by the (x,y) coordinates of its four vertices in counter-clockwise order.
    '''
    # This function is NOT USABLE, so it stops with a clear message:
    #  * it called `is_close()`, which is not defined anywhere => NameError at the first convex quadrangle;
    #  * it tests all the combinations of 4 points, which is O(N^4) (about 4e10 combinations for 1000 points),
    #    so it never finishes on real data;
    #  * `quadrangle_area()` gives a wrong area when the 4 points are not given in order around the quadrangle.
    # The old code was removed. To build quadrangles from a cloud of points, use `geomesh.Tri2Quad()` instead.
    from .util import printEE
    printEE('[mogpt.get_quadrangles()]: this experimental function does not work and was disabled,',
            'use `Tri2Quad()` (mojito/geomesh.py) instead!')

def is_convex(p1, p2, p3, p4):
    '''Check if four points form a convex quadrangle.'''
    # Compute the cross product of the vectors p1p2 and p1p3
    v1 = p2 - p1
    v2 = p3 - p1
    cp1 = v1[0] * v2[1] - v1[1] * v2[0]
    
    # Compute the cross product of the vectors p1p2 and p1p4
    v3 = p4 - p1
    cp2 = v1[0] * v3[1] - v1[1] * v3[0]
    
    # Compute the cross product of the vectors p3p4 and p3p2
    v4 = p2 - p3
    v5 = p4 - p3
    cp3 = v4[0] * v5[1] - v4[1] * v5[0]
    
    # Compute the cross product of the vectors p3p4 and p3p1
    v6 = p1 - p3
    cp4 = v4[0] * v6[1] - v4[1] * v6[0]
    
    # Check if the cross products have the same sign
    return (cp1 * cp2 > 0) and (cp3 * cp4 > 0)



#def compute_area(p1, p2, p3, p4):
#    '''Compute the area of

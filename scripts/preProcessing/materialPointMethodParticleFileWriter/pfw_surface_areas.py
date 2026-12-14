"""Reference surface measure carried by a particle produced by the PFW.

Exact planar intersection of its emitted Cartesian box or simplex.  In 2D the
intersection line is multiplied by the chosen physical thickness; axisymmetric
area is the surface of revolution of the intersection segment.  No area is
created for a surface-band particle whose material domain misses its plane.
"""
import itertools
import math
import numpy as np


def _unique(pts, scale):
    out=[]
    for p in pts:
        if not any(np.linalg.norm(p-q) <= 1e-10*scale for q in out):
            out.append(p)
    return out


def particle_surface_area(center, widths, normal, surface_offset, vertices=None,
                          plane_strain=False, thickness=1.0, axisymmetric=False):
    center=np.asarray(center, dtype=float)
    widths=np.asarray(widths, dtype=float)
    normal=np.asarray(normal, dtype=float)
    offset=np.asarray(surface_offset, dtype=float)
    dim = 2 if (plane_strain or axisymmetric) else 3
    n=normal[:dim]
    norm=float(np.linalg.norm(n))
    if not norm > 1e-14 or not np.isfinite(norm):
        return 0.0
    n=n/norm
    origin=(center+offset)[:dim]
    if vertices is not None:
        v=np.asarray(vertices,dtype=float)[:,:dim]
        # Native triangle/tetrahedron: all vertex pairs are potential edges.
        edges=list(itertools.combinations(range(len(v)),2))
    else:
        width=widths[:dim]
        corners=list(itertools.product((-0.5,0.5),repeat=dim))
        v=np.asarray([center[:dim]+width*np.asarray(c) for c in corners])
        edges=[(i,j) for i in range(len(v)) for j in range(i+1,len(v))
               if sum(a!=b for a,b in zip(corners[i],corners[j]))==1]
    scale=max(1.0e-30, float(np.max(np.abs(widths[:dim]))))
    d=(v-origin)@n
    # Coincident vertices and intersected edges are all needed for degenerate
    # planes through a vertex/edge. Deduplication avoids double measures.
    points=[v[i] for i in range(len(v)) if abs(d[i]) <= 1e-11*scale]
    for i,j in edges:
        if d[i]*d[j] < 0.0:
            t=d[i]/(d[i]-d[j]); points.append(v[i]+t*(v[j]-v[i]))
    pts=_unique(points,scale)
    if dim==2:
        if len(pts)<2: return 0.0
        direction=np.array((-n[1],n[0]))
        pts=sorted(pts,key=lambda p: np.dot(p,direction))
        p,q=pts[0],pts[-1]
        length=float(np.linalg.norm(q-p))
        if axisymmetric:
            # Exact for a straight meridional segment; the radius varies
            # linearly, so integral 2*pi*r ds uses the mean radius.
            return 2*math.pi*length*max(0.0,0.5*(p[0]+q[0]))
        return length*thickness
    if len(pts)<3: return 0.0
    # Convex intersection polygon: cyclic angle order in the tangent plane.
    ref=np.array((1.,0.,0.)) if abs(n[0])<0.9 else np.array((0.,1.,0.))
    u=np.cross(n,ref);u/=np.linalg.norm(u)
    w=np.cross(n,u)
    centroid=np.mean(pts,axis=0)
    pts=sorted(pts,key=lambda p: math.atan2(np.dot(p-centroid,w),np.dot(p-centroid,u)))
    area=0.0
    for i,p in enumerate(pts):
        q=pts[(i+1)%len(pts)]
        area+=np.dot(n,np.cross(p-centroid,q-centroid))
    return max(0.0,0.5*area)

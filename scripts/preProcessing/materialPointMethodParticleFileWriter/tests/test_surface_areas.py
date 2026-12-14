"""Standalone reference-surface geometry regressions (no GEOS build required)."""
import math
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from pfw_surface_areas import particle_surface_area as a
from pfw_reference_geometry import box_tetrahedra, box_triangles


def close(actual, expected, msg):
    assert abs(actual-expected) < 1e-10*max(1.0, abs(expected)), (msg,actual,expected)


def run():
    close(a([0,0,0],[1,1,1],[1,0,0],[0,0,0]), 1.0, 'cube x plane')
    close(a([0,0,0],[1,1,1],[1,1,0],[0,0,0]), math.sqrt(2), 'cube diagonal')
    close(a([0,0,0],[1,1,1],[1,0,0],[0.5,0,0]),1.0,'cube face')
    close(a([0,0,0],[1,1,1],[1,0,0],[1.0,0,0]),0.0,'nonintersecting surface band')
    close(a([0,0,0],[2,2,1],[1,0,0],[0,0,0],plane_strain=True,thickness=2.5), 5.0,'plane strain thickness')
    close(a([2,0,0],[2,2,1],[0,1,0],[0,0,0],axisymmetric=True),8*math.pi,'revolved r=1..3')
    triangle=np.array([[0,0,0],[1,0,0],[0,1,0]])
    close(a([1/3,1/3,0],[1,1,1],[1,0,0],[0.5-1/3,0,0],triangle,plane_strain=True,thickness=2),1.0,'native triangle clip')
    tet=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    close(a([0.25]*3,[1]*3,[0,0,1],[0,0,-0.25],tet),0.5,'native tetrahedron face')
    total = sum(a(tcenter, tsize, [1,0,0], [-tcenter[0]], tet)
                for tcenter,tsize,tet in box_tetrahedra([0,0,0],[1,1,1]))
    close(total,1.0,'six CPTI tetrahedron faces partition cube cut area')
    total = sum(a(tcenter, tsize, [1,0,0], [-tcenter[0]], tri,
                  plane_strain=True,thickness=2.0)
                for tcenter,tsize,tri in box_triangles([0,0,0],[1,1,1]))
    close(total,2.0,'two CPTI triangles partition plane-strain cut area')
    # Large coordinate offsets must not change the area by more than roundoff.
    close(a([10000,0,0],[1e-3,1e-3,1e-3],[1,0,0],[0,0,0]),1e-6,'offset invariant measure')
    print('11 surface area cases pass')

if __name__=='__main__': run()

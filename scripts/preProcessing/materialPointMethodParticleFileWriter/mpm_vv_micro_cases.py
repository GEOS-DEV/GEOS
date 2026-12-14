"""Tiny independent GEOS MPM integration fixtures.

Each case tests free translation under a different *real solver* mapping/update or
coordinate formulation.  The analytical invariant is v(t)=v0,
x(t)-x(t0)=v0*(t-t0), sigma(t)=0.  L-bar cases additionally assert
that the enabled optional path does not create pressure in a zero-divergence
field; they are NOT tests of nonuniform L-bar averaging (covered by the
production-header numerical tests).
"""

STOP = 0.012
YOUNG = 1000.0
RHO = 1000.0

CASES = {
    'q1_plane': dict(dimension='plane', particle=0, update='PIC', capability='Q1 single-point mapping and PIC transfer'),
    'q1_3d': dict(dimension='3d', particle=0, update='PIC', capability='3D Q1 single-point mapping'),
    'axisym_q1': dict(dimension='axisym', particle=0, update='FLIP', capability='axisymmetric Q1 hoop and ring volume'),
    'axisym_near_axis': dict(dimension='axisym', particle=2, update='FLIP', capability='near-axis CPDI with ring-volume integration'),
    'cpdi_3d': dict(dimension='3d', particle=2, update='FLIP', capability='3D CPDI mapping and FLIP'),
    'pic_plane': dict(dimension='plane', particle=2, update='PIC', capability='PIC G2P + native plane strain'),
    'flip_plane': dict(dimension='plane', particle=2, update='FLIP', capability='FLIP G2P'),
    'xpic_plane': dict(dimension='plane', particle=2, update='XPIC', order=2, capability='XPIC order 2'),
    'fmpm_plane': dict(dimension='plane', particle=2, update='FMPM', order=2, capability='FMPM order 2'),
    'bspline_plane': dict(dimension='plane', particle=1, update='PIC', capability='cubic B-spline mapping'),
    'cpti_plane': dict(dimension='plane', particle=3, update='FLIP', capability='CPTI triangle mapping'),
    'pic_3d': dict(dimension='3d', particle=2, update='PIC', capability='Cartesian 3D solver'),
    'axisym_axial': dict(dimension='axisym', particle=2, update='FLIP', capability='axisymmetric hoop and axis BC'),
    'axisym_cpti': dict(dimension='axisym', particle=3, update='FLIP', capability='axisymmetric CPTI ring mapping'),
    'thickness_half': dict(dimension='plane', particle=2, update='FLIP', thickness=0.05,
                           capability='native plane strain physical thickness'),
    'thickness_double': dict(dimension='plane', particle=2, update='FLIP', thickness=0.10,
                             capability='native plane strain physical thickness'),
    'lbar_sph_zero': dict(dimension='plane', particle=2, update='FLIP', lbar=1,
                          capability='LBar=1 zero-divergence invariance'),
    'lbar_volume_zero': dict(dimension='plane', particle=2, update='FLIP', lbar=2,
                             capability='LBar=2 zero-divergence invariance'),
}


def velocity(case):
    return (0.0, 0.10, 0.0) if case['dimension'] == 'axisym' else (0.10, -0.06, 0.0)

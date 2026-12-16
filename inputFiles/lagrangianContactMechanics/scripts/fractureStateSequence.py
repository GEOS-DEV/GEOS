"""
Curve checks for ContactMechanics_FractureStateSequence_smoke.xml.

The deck moves the front face of a two-block model through four load phases (see the deck header). Every fault
element sees the same load, so each history row must hold a single fracture state:

    row 0, step t = 0 to 1, compression, no tangential motion   -> stick
    rows 1 and 2, steps t = 1 to 3, tangential motion           -> slip
    row 3, step t = 3 to 4, tension                             -> open

Each function receives the content of fractureStateSequence.hdf5 and returns an array of the same shape as the
GEOS array. For the fracture state, the expected values are built from the load tables of the deck. For the traction
and the displacement jump, the function checks the contact conditions of each state and returns the GEOS values if
they hold, or the GEOS values shifted by one if they do not, so that the curve check fails.

In parallel runs, TimeHistory sizes each row for the largest element count it has seen across ranks and pads the
unused entries with zeros, so a row can be longer than the number of fault elements, and datasets of different types
can have different lengths. The checks therefore only look at the entries whose element center is set (padding has a
zero center, and no fault element of this deck sits at the origin), counted once per center, and leave the other
entries unchanged in the returned array.
"""

import os
import xml.etree.ElementTree as ElementTree

import numpy as np

STICK = 0
NEW_SLIP = 1
SLIP = 2
OPEN = 3

DECK_DIR = os.path.join( os.path.dirname( os.path.abspath( __file__ ) ), '..' )
SMOKE_DECK = os.path.join( DECK_DIR, 'ContactMechanics_FractureStateSequence_smoke.xml' )
BASE_DECK = os.path.join( DECK_DIR, 'FractureStateSequence_base.xml' )


def read_table( root, name ):
    for table in root.iter( 'TableFunction' ):
        if table.get( 'name' ) == name:
            coordinates = [ float( v ) for v in table.get( 'coordinates' ).strip( '{} ' ).split( ',' ) ]
            values = [ float( v ) for v in table.get( 'values' ).strip( '{} ' ).split( ',' ) ]
            return np.array( coordinates ), np.array( values )
    raise ValueError( f'TableFunction {name} not found in {SMOKE_DECK}' )


def read_time_step( root ):
    for event in root.iter( 'PeriodicEvent' ):
        if event.get( 'name' ) == 'solverApplications':
            return float( event.get( 'forceDt' ) )
    raise ValueError( f'solverApplications event not found in {SMOKE_DECK}' )


def read_friction_coefficient():
    root = ElementTree.parse( BASE_DECK ).getroot()
    return float( root.find( 'Constitutive/Coulomb' ).get( 'defaultFrictionCoefficient' ) )


def stabilization_normal_jump_bound( normal_traction ):
    """
    Bound on the normal jump of a closed (stick or slip) element.

    The LM residual of a closed element asks for a zero normal jump, but the TPFA stabilization adds to it, for each
    neighbor along the fault, a term equal to a compliance times the difference of their tractions
    (SolidMechanicsLagrangeContact::assembleStabilization). For two hexahedra of size hx (normal to the fault),
    hy and hz on each side, that compliance divided by the element area is hx / ( 8 M ), with
    M = E / ( ( 1 + nu ) ( 1 - 2 nu ) ) * 2 / 9 * ( 2 - 3 nu ) the stiffness estimate of the code (scaling coefficient 1).
    With at most four neighbors, |normal jump| <= 4 * hx / ( 8 M ) * ( range of the normal traction ).
    The normalDisplacementTolerance of the solver only decides when an open element closes again; it does not bound
    the jump of a closed element.
    """
    root = ElementTree.parse( BASE_DECK ).getroot()
    rock = root.find( 'Constitutive/ElasticIsotropic' )
    K = float( rock.get( 'defaultBulkModulus' ) )
    G = float( rock.get( 'defaultShearModulus' ) )
    E = 9.0 * K * G / ( 3.0 * K + G )
    nu = ( 3.0 * K - 2.0 * G ) / ( 2.0 * ( 3.0 * K + G ) )
    M = E / ( ( 1.0 + nu ) * ( 1.0 - 2.0 * nu ) ) * 2.0 / 9.0 * ( 2.0 - 3.0 * nu )

    mesh = root.find( 'Mesh/InternalMesh' )
    x = [ float( v ) for v in mesh.get( 'xCoords' ).strip( '{} ' ).split( ',' ) ]
    nx = int( mesh.get( 'nx' ).strip( '{} ' ) )
    hx = ( x[ -1 ] - x[ 0 ] ) / nx

    traction_range = np.max( normal_traction ) - np.min( normal_traction )
    return 4.0 * hx / ( 8.0 * M ) * traction_range


def element_indices( kwargs, name, row, width ):
    """
    Indices of the actual fault elements in a history row: element center set, first occurrence of each center.
    """
    centers = np.asarray( kwargs[ f'{name} elementCenter' ], dtype=float )
    centers = centers[ min( row, centers.shape[ 0 ] - 1 ) ]
    indices = []
    seen = set()
    for index in range( min( width, centers.shape[ 0 ] ) ):
        center = centers[ index ]
        if np.linalg.norm( center ) == 0.0:
            continue
        key = tuple( np.round( center, 8 ) )
        if key not in seen:
            seen.add( key )
            indices.append( index )
    return np.array( indices, dtype=int )


def expected_states( times ):
    """
    Expected state at the end of each step. A history row is stamped with the start time of its step.
    The fault opens when the front face is pulled out, slips when it is compressed and moved tangentially
    during the step (the moves are far beyond the Coulomb limit), and sticks otherwise.
    """
    root = ElementTree.parse( SMOKE_DECK ).getroot()
    tn, un = read_table( root, 'normalDisplacementFunction' )
    ts, us = read_table( root, 'shearDisplacementFunction' )
    dt = read_time_step( root )

    states = []
    for t_start in np.ravel( times ):
        t_end = t_start + dt
        normal_end = np.interp( t_end, tn, un )
        shear_increment = np.interp( t_end, ts, us ) - np.interp( t_start, ts, us )
        if normal_end > 0.0:
            states.append( OPEN )
        elif shear_increment > 0.0:
            states.append( SLIP )
        else:
            states.append( STICK )
    return np.array( states )


def row_states( kwargs, name ):
    return expected_states( kwargs[ f'{name} Time' ] )


def flag( values, failures, name ):
    if failures:
        print( f'{name} check failed:' )
        for failure in failures:
            print( f'  {failure}' )
        return values + 1.0
    return values


def check_fracture_state( **kwargs ):
    state = np.asarray( kwargs[ 'fractureState' ] )
    states = row_states( kwargs, 'fractureState' )
    expected = state.copy()
    for row, row_state in enumerate( states ):
        indices = element_indices( kwargs, 'fractureState', row, state.shape[ 1 ] )
        if indices.size == 0:
            print( f'fractureState check failed: no fault element found in row {row}' )
            return state + 1
        # A converged slip element may still be labeled new slip; both mean slip.
        accepted = ( row_state == SLIP ) & ( state[ row, indices ] == NEW_SLIP )
        expected[ row, indices ] = np.where( accepted, NEW_SLIP, row_state )
    return expected


def check_traction( **kwargs ):
    traction = np.asarray( kwargs[ 'traction' ], dtype=float )
    states = row_states( kwargs, 'traction' )
    mu = read_friction_coefficient()

    rows = [ traction[ row, element_indices( kwargs, 'traction', row, traction.shape[ 1 ] ) ]
             for row in range( traction.shape[ 0 ] ) ]
    scale = max( np.max( np.abs( r[ :, 0 ] ) ) for r in rows if r.size > 0 )
    failures = []
    for row, ( state, values ) in enumerate( zip( states, rows ) ):
        if values.size == 0:
            failures.append( f'row {row}: no fault element found' )
            continue
        normal = values[ :, 0 ]
        tangential = np.sqrt( values[ :, 1 ]**2 + values[ :, 2 ]**2 )
        if state in ( STICK, SLIP ) and not np.all( normal < 0.0 ):
            failures.append( f'row {row}: normal traction not compressive' )
        if state == STICK and np.max( tangential ) > 1.0e-6 * scale:
            failures.append( f'row {row}: shear traction {np.max( tangential )} on a stick fault with no '
                             'tangential load' )
        if state == SLIP:
            limit = mu * np.abs( normal )
            error = np.max( np.abs( tangential - limit ) / limit )
            if error > 1.0e-3:
                failures.append( f'row {row}: shear traction differs from the Coulomb limit by {error:.2e}' )
        if state == OPEN and np.max( np.abs( values ) ) > 1.0e-6 * scale:
            failures.append( f'row {row}: traction {np.max( np.abs( values ) )} on an open fault' )
    return flag( traction, failures, 'traction' )


def check_displacement_jump( **kwargs ):
    jump = np.asarray( kwargs[ 'displacementJump' ], dtype=float )
    states = row_states( kwargs, 'displacementJump' )
    traction = np.asarray( kwargs[ 'traction' ], dtype=float )

    rows = [ jump[ row, element_indices( kwargs, 'displacementJump', row, jump.shape[ 1 ] ) ]
             for row in range( jump.shape[ 0 ] ) ]
    # Round-off level for quantities that the solution makes exactly zero
    tolerance = 1.0e-6 * max( np.max( np.abs( r ) ) for r in rows if r.size > 0 )
    failures = []
    previous_slip = None
    for row, ( state, values ) in enumerate( zip( states, rows ) ):
        if values.size == 0:
            failures.append( f'row {row}: no fault element found' )
            continue
        normal = values[ :, 0 ]
        tangential = np.sqrt( values[ :, 1 ]**2 + values[ :, 2 ]**2 )
        if state in ( STICK, SLIP ):
            normal_traction = traction[ row, element_indices( kwargs, 'traction', row, traction.shape[ 1 ] ), 0 ]
            bound = stabilization_normal_jump_bound( normal_traction ) + tolerance
            if np.max( np.abs( normal ) ) > bound:
                failures.append( f'row {row}: normal jump {np.max( np.abs( normal ) )} on a closed fault exceeds '
                                 f'the stabilization bound {bound:.3e}' )
        if state == STICK and np.max( tangential ) > tolerance:
            failures.append( f'row {row}: tangential jump {np.max( tangential )} on a stick fault' )
        if state == SLIP:
            if np.min( tangential ) <= tolerance:
                failures.append( f'row {row}: no tangential jump on a slipping fault' )
            if previous_slip is not None and np.any( tangential <= previous_slip + tolerance ):
                failures.append( f'row {row}: tangential jump did not grow during a slip step' )
            previous_slip = tangential
        if state == OPEN and np.min( normal ) <= tolerance:
            failures.append( f'row {row}: normal jump not positive on an open fault' )
    return flag( jump, failures, 'displacementJump' )

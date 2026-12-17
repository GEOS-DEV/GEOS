import argparse
import numpy as np
import csv
import os
import math
import xml.etree.ElementTree as ElementTree
from rs_parameters import RateAndStateParameters


def cellCenters(coords, numCells):
    # Cell centers of an InternalMesh direction given by its block coordinates and cells per block
    nodes = [coords[0]]
    for i, n in enumerate(numCells):
        nodes.extend(np.linspace(coords[i], coords[i + 1], n + 1)[1:])
    nodes = np.array(nodes)
    return (0.5 * (nodes[1:] + nodes[:-1])).tolist()


def faultCellCenters(meshFile):
    # In-plane cell centers of the mesh defined in the BP7 base deck
    mesh = ElementTree.parse(meshFile).find('Mesh/InternalMesh')
    values = lambda key, kind: [kind(v) for v in mesh.get(key).strip('{} ').split(',')]
    return (cellCenters(values('xCoords', float), values('nx', int)),
            cellCenters(values('yCoords', float), values('ny', int)))

class BP7:
    def __init__(self):
        self.x = [-500, 500]
        self.y = [-500, 500]
        self.z = [-500, 500]
        self.Rn = 150
        self.Vinit = 1.0e-9
        self.Vzero = 1.0e-20
        self.normalTraction = 25e6 
        self.T = 1
        self.deltaTau = 1.75e6
        self.rsParameters = RateAndStateParameters()

    def reference_shearTraction( self, r ): 
        inner_expression = self.Vinit / (2* self.rsParameters.Vstar) * math.exp( ( self.rsParameters.f + self.rsParameters.b * math.log( self.rsParameters.Vstar / self.Vinit ) ) / self.rsParameters.a( r ) )
        t0 = self.normalTraction * self.rsParameters.a(r) *  math.asinh( inner_expression ) + self.rsParameters.shearImpedance() * self.Vinit
        tx = t0 * self.Vinit / np.linalg.norm([self.Vinit, self.Vzero])
        ty = t0 * self.Vzero / np.linalg.norm([self.Vinit, self.Vzero])
        return [tx, ty]

    def nucleation_forcing( self, r, t ):
        return self.deltaTau * self.G1( r ) * self.G2( t )

    def G1(self, r):
        if ( r >= self.Rn ):
            return 0.
        else:
            return math.exp( r**2 / (r**2 - self.Rn**2) )

    def G2(self, t):
        if (t > self.T):
            return 1.0
        else:
            return math.exp((t-self.T)**2 / (t*(t-2*self.T)))

    def initialState( self ):
        theta = self.rsParameters.Drs / self.Vinit
        print( f'theta = {theta}' )
        Psi = self.rsParameters.f + self.rsParameters.b * math.log( self.rsParameters.Vstar * theta / self.rsParameters.Drs )
        return Psi        

# Function to save a numpy array to a .geos file
def save_to_file(filename, data):
    with open(filename, 'w', newline='') as file:
        writer = csv.writer(file)
        for value in data:
            writer.writerow([value])

def writeBP7Tables( data_to_save, dir ):    
    # Loop through the dictionary and save each file
    for filename, data in data_to_save.items():
        if ( not os.path.isdir(dir) ):
            os.mkdir(dir)
        save_to_file(f'{dir}/{filename}.geos', data)

def calcualteBP7Parameters( dir, printTables, meshFile ):
    bp7 = BP7()
    if (printTables):
        # The tables are sampled at the cell centers so that nearest interpolation is exact
        xcoords, ycoords = faultCellCenters(meshFile)
        tcoords = np.linspace(1e-6, 1.0, 1000).tolist()
        tcoords.append( 3.156e+8 )
        # Prepare lists to store data
        data = { 'z': [0.0], 'x': xcoords, 'y': ycoords, 'backgroungShearTraction_x': [], 'backgroungShearTraction_y': [], 'a': [] }
        # The first coordinate varies fastest in the table files
        for y in ycoords:
            for x in xcoords:
                r = np.sqrt(x**2 + y**2)
                tau0 = bp7.reference_shearTraction( r )
                data['backgroungShearTraction_x'].append( tau0[0] )
                data['backgroungShearTraction_y'].append( tau0[1] )
                data['a'].append( bp7.rsParameters.a(r) )
    
        writeBP7Tables( data, dir )  
        forcing_data = { 'z': [0.0], 'x': xcoords, 'y': ycoords, 't': tcoords, 'stressPerturbation_x': [] }

        xnc = -50.0
        ync = -50.0
        
        for t in tcoords:
            for y in ycoords:
                for x in xcoords:
                    rn = np.sqrt((x - xnc)**2 + (y - ync)**2)
                    forcing_data['stressPerturbation_x'].append( bp7.nucleation_forcing( rn, t ) )

        writeBP7Tables( forcing_data, dir ) 

    print( f'initial state variable = {bp7.initialState()}' )
    print( f'shearImpedance = {bp7.rsParameters.shearImpedance() }' )
   
     
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('-pt', '--print-tables', type=bool, help='whether to print tables or not', default=False)
    parser.add_argument('-d', '--dir', type=str, help='output dir', default='.')
    parser.add_argument('-m', '--mesh-file', type=str, help='deck that defines the mesh',
                        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'SCEC_BP7_QD_base.xml'))
    args = parser.parse_args()
    normalized_dir = os.path.abspath( args.dir )
    calcualteBP7Parameters( normalized_dir, args.print_tables, args.mesh_file )


    
  
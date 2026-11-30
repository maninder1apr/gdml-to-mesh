#pragma once

#include <G4VSolid.hh>

#include <G4GenericPolycone.hh>
#include <G4IntersectionSolid.hh>
#include <G4MultiUnion.hh>
#include <G4Orb.hh>
#include <G4Polycone.hh>
#include <G4Ellipsoid.hh>
#include <G4Torus.hh>
#include <G4Sphere.hh>
#include <G4UnionSolid.hh>
#include <G4SubtractionSolid.hh>
#include <G4DisplacedSolid.hh>
#include <G4TessellatedSolid.hh>

#include <TopoDS_Shape.hxx>

class SolidConverter {

public:

    TopoDS_Shape Convert(G4VSolid* solid);

    // Fallback for tessellated solids and every type without a native
    // converter: the facets (G4Polyhedron for the latter) sewn into a closed
    // solid; exact for planar faces only. Falls back to the sewn faces with
    // a warning if they do not close; null if G4 cannot tessellate.
    TopoDS_Shape ConvertViaPolyhedron(G4VSolid* solid);

    // Native OCC converters (fast, exact)
    // G4Polycone and G4GenericPolycone (both instantiated in the .cc):
    // revolves the (r, z) outline Geant4 navigates into a solid
    template <class PolyconeT>
    TopoDS_Shape ConvertPolycone(PolyconeT* solid);
    TopoDS_Shape ConvertEllipsoid(G4Ellipsoid* solid);
    TopoDS_Shape ConvertTorus(G4Torus* solid);
    TopoDS_Shape ConvertUnion(G4UnionSolid* solid);
    TopoDS_Shape ConvertIntersection(G4IntersectionSolid* solid);
    TopoDS_Shape ConvertDisplaced(G4DisplacedSolid* solid);
    TopoDS_Shape ConvertMultiUnion(G4MultiUnion* solid);
    TopoDS_Shape ConvertSubtraction(G4SubtractionSolid* solid);
};

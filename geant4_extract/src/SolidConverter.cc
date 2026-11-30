#include "SolidConverter.hh"

#include <G4Box.hh>
#include <G4Cons.hh>
#include <G4DisplacedSolid.hh>
#include <G4Ellipsoid.hh>
#include <G4GenericPolycone.hh>
#include <G4IntersectionSolid.hh>
#include <G4MultiUnion.hh>
#include <G4Orb.hh>
#include <G4Polycone.hh>
#include <G4Polyhedron.hh>
#include <G4Sphere.hh>
#include <G4SubtractionSolid.hh>
#include <G4SystemOfUnits.hh>
#include <G4TessellatedSolid.hh>
#include <G4ThreeVector.hh>
#include <G4Torus.hh>
#include <G4Tubs.hh>
#include <G4UnionSolid.hh>
#include <G4VFacet.hh>

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>

#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>

#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>

#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepPrimAPI_MakeTorus.hxx>

#include <BRep_Tool.hxx>
#include <ShapeFix_Solid.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Wire.hxx>

#include <TopLoc_Location.hxx>

#include <cmath>

#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_GTrsf.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

#include <iostream>
#include <string>
#include <vector>

// ============================================================
// helper: Geant4 transform -> OCC transform
// ============================================================

static gp_Trsf BuildTransform(const G4RotationMatrix &rot,
                              const G4ThreeVector &trans) {
  gp_Trsf trsf;
  double tx = trans.x() / mm;
  double ty = trans.y() / mm;
  double tz = trans.z() / mm;
  trsf.SetValues(rot.xx(), rot.xy(), rot.xz(), tx, rot.yx(), rot.yy(), rot.yz(),
                 ty, rot.zx(), rot.zy(), rot.zz(), tz);
  return trsf;
}

// ============================================================
// helper: planar facets -> closed solid
//
// Each facet becomes one face (a non-planar polygon a triangle fan). The
// sewing tolerance is far below any feature size: neighbouring facets
// share identical vertices, so only coincident edges must be matched.
//
// One closed shell becomes an outward-oriented SOLID; a bare shell has
// no volume, so Booleans cannot cut it and inside/outside classification
// is unreliable. Coplanar neighbours are then merged into one face
// (UnifySameDomain): fewer faces to compare in the interface extraction,
// same geometry. Anything else is returned as sewn, with a warning.
// ============================================================

static TopoDS_Shape
SewFacetsToSolid(const std::vector<std::vector<gp_Pnt>> &facets,
                 const std::string &name) {
  constexpr double kSewTol = 1e-6; // mm
  constexpr double kDupTol = 1e-9; // mm

  BRepBuilderAPI_Sewing sew(kSewTol);
  int added = 0, skipped = 0;

  auto add_polygon = [&](const std::vector<gp_Pnt> &pts) -> bool {
    BRepBuilderAPI_MakePolygon poly;
    for (const auto &p : pts)
      poly.Add(p);
    poly.Close();
    if (!poly.IsDone())
      return false;
    BRepBuilderAPI_MakeFace face(poly.Wire(), Standard_True);
    if (!face.IsDone())
      return false;
    sew.Add(face.Face());
    ++added;
    return true;
  };

  for (const auto &raw : facets) {
    std::vector<gp_Pnt> pts;
    for (const auto &p : raw)
      if (pts.empty() || pts.back().Distance(p) > kDupTol)
        pts.push_back(p);
    while (pts.size() > 1 && pts.front().Distance(pts.back()) <= kDupTol)
      pts.pop_back();
    if (pts.size() < 3) {
      ++skipped;
      continue;
    }
    if (add_polygon(pts))
      continue;
    if (pts.size() == 3) {
      ++skipped;
      continue;
    }
    // not planar enough for one face: fan triangulation
    for (size_t k = 1; k + 1 < pts.size(); ++k)
      if (!add_polygon({pts[0], pts[k], pts[k + 1]}))
        ++skipped;
  }
  if (added == 0)
    return TopoDS_Shape();

  sew.Perform();
  TopoDS_Shape sewn = sew.SewedShape();

  int nshell = 0;
  TopoDS_Shell shell;
  for (TopExp_Explorer e(sewn, TopAbs_SHELL); e.More(); e.Next()) {
    shell = TopoDS::Shell(e.Current());
    ++nshell;
  }
  if (nshell != 1 || sew.NbFreeEdges() > 0 || !BRep_Tool::IsClosed(shell)) {
    std::cout << "SewFacetsToSolid: " << name << " is not one closed shell ("
              << nshell << " shell(s), " << sew.NbFreeEdges()
              << " free edge(s), " << skipped
              << " degenerate facet(s)); keeping the sewn faces, NOT a solid"
              << std::endl;
    return sewn;
  }

  TopoDS_Shape result = ShapeFix_Solid().SolidFromShell(shell);
  ShapeUpgrade_UnifySameDomain unify(result, Standard_True, Standard_True,
                                     Standard_False);
  unify.Build();
  if (!unify.Shape().IsNull())
    result = unify.Shape();
  return result;
}

// ============================================================
// dispatcher
// ============================================================

TopoDS_Shape SolidConverter::Convert(G4VSolid *solid) {
  // ── box ─────────────────────────────────────────────────
  if (auto *box = dynamic_cast<G4Box *>(solid)) {
    double dx = 2.0 * box->GetXHalfLength();
    double dy = 2.0 * box->GetYHalfLength();
    double dz = 2.0 * box->GetZHalfLength();
    gp_Pnt corner(-dx / 2.0, -dy / 2.0, -dz / 2.0);
    return BRepPrimAPI_MakeBox(corner, dx, dy, dz);
  }

  // ── tubs ─────────────────────────────────────────────────
  if (auto *tubs = dynamic_cast<G4Tubs *>(solid)) {
    double rmin = tubs->GetInnerRadius();
    double rmax = tubs->GetOuterRadius();
    double h = 2.0 * tubs->GetZHalfLength();
    double sphi = tubs->GetStartPhiAngle();
    double dphi = tubs->GetDeltaPhiAngle();
    gp_Ax2 ax(gp_Pnt(0, 0, -h / 2.0), gp_Dir(0, 0, 1),
              gp_Dir(std::cos(sphi), std::sin(sphi), 0.0));
    constexpr double kTwoPi = 2.0 * 3.14159265358979323846;
    bool full = (dphi <= 0.0) || (dphi >= kTwoPi - 1e-9);
    auto make_cyl = [&](double r) -> TopoDS_Shape {
      return full ? BRepPrimAPI_MakeCylinder(ax, r, h).Shape()
                  : BRepPrimAPI_MakeCylinder(ax, r, h, dphi).Shape();
    };
    TopoDS_Shape outer = make_cyl(rmax);
    if (rmin <= 0.0)
      return outer;
    return BRepAlgoAPI_Cut(outer, make_cyl(rmin));
  }

  // ── cons ─────────────────────────────────────────────────
  if (auto *cons = dynamic_cast<G4Cons *>(solid)) {
    double rmin1 = cons->GetInnerRadiusMinusZ();
    double rmax1 = cons->GetOuterRadiusMinusZ();
    double rmin2 = cons->GetInnerRadiusPlusZ();
    double rmax2 = cons->GetOuterRadiusPlusZ();
    double h = 2.0 * cons->GetZHalfLength();
    double sphi = cons->GetStartPhiAngle();
    double dphi = cons->GetDeltaPhiAngle();
    constexpr double kTwoPi = 2.0 * 3.14159265358979323846;
    bool full_phi = (dphi <= 0.0) || (dphi >= kTwoPi - 1e-9);
    gp_Ax2 ax(gp_Pnt(0, 0, -h / 2.0), gp_Dir(0, 0, 1),
              gp_Dir(std::cos(sphi), std::sin(sphi), 0.0));
    auto make_frustum = [&](double rb, double rt) -> TopoDS_Shape {
      if (std::abs(rb - rt) < 1e-9)
        return full_phi ? BRepPrimAPI_MakeCylinder(ax, rb, h).Shape()
                        : BRepPrimAPI_MakeCylinder(ax, rb, h, dphi).Shape();
      return full_phi ? BRepPrimAPI_MakeCone(ax, rb, rt, h).Shape()
                      : BRepPrimAPI_MakeCone(ax, rb, rt, h, dphi).Shape();
    };
    TopoDS_Shape outer = make_frustum(rmax1, rmax2);
    if (rmin1 <= 0.0 && rmin2 <= 0.0)
      return outer;
    return BRepAlgoAPI_Cut(outer, make_frustum(rmin1, rmin2));
  }

  // ── orb ──────────────────────────────────────────────────
  if (auto *orb = dynamic_cast<G4Orb *>(solid))
    return BRepPrimAPI_MakeSphere(orb->GetRadius() / mm).Shape();

  // ── sphere ───────────────────────────────────────────────
  if (auto *sph = dynamic_cast<G4Sphere *>(solid)) {
    double rmin = sph->GetInnerRadius() / mm;
    double rmax = sph->GetOuterRadius() / mm;
    double sphi = sph->GetStartPhiAngle();
    double dphi = sph->GetDeltaPhiAngle();
    double stheta = sph->GetStartThetaAngle();
    double dtheta = sph->GetDeltaThetaAngle();
    constexpr double kPi = 3.14159265358979323846;
    constexpr double kTwoPi = 2.0 * kPi;
    bool full_phi = (dphi <= 0.0) || (dphi >= kTwoPi - 1e-9);
    bool full_theta = (dtheta <= 0.0) || (dtheta >= kPi - 1e-9);
    bool full = full_phi && full_theta;
    gp_Ax2 ax(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1),
              gp_Dir(std::cos(sphi), std::sin(sphi), 0.0));
    double a1 = kPi / 2.0 - (stheta + dtheta);
    double a2 = kPi / 2.0 - stheta;
    auto make_sphere = [&](double r) -> TopoDS_Shape {
      if (full)
        return BRepPrimAPI_MakeSphere(ax, r).Shape();
      double a3 = full_phi ? kTwoPi : dphi;
      return BRepPrimAPI_MakeSphere(ax, r, a1, a2, a3).Shape();
    };
    if (rmin <= 0.0)
      return make_sphere(rmax);
    return BRepAlgoAPI_Cut(make_sphere(rmax), make_sphere(rmin));
  }

  // ── polycone ─────────────────────────────────────────────
  if (auto *poly = dynamic_cast<G4Polycone *>(solid))
    return ConvertPolycone(poly);

  // ── generic polycone ─────────────────────────────────────
  if (auto *poly = dynamic_cast<G4GenericPolycone *>(solid))
    return ConvertPolycone(poly);

  // ── ellipsoid ────────────────────────────────────────────
  if (auto *ell = dynamic_cast<G4Ellipsoid *>(solid))
    return ConvertEllipsoid(ell);

  // ── torus ────────────────────────────────────────────────
  if (auto *tor = dynamic_cast<G4Torus *>(solid))
    return ConvertTorus(tor);

  // ── union ────────────────────────────────────────────────
  if (auto *uni = dynamic_cast<G4UnionSolid *>(solid))
    return ConvertUnion(uni);

  // ── subtraction ──────────────────────────────────────────
  if (auto *sub = dynamic_cast<G4SubtractionSolid *>(solid))
    return ConvertSubtraction(sub);

  // ── intersection ─────────────────────────────────────────
  if (auto *isec = dynamic_cast<G4IntersectionSolid *>(solid))
    return ConvertIntersection(isec);

  // ── displaced solid ──────────────────────────────────────
  if (auto *disp = dynamic_cast<G4DisplacedSolid *>(solid))
    return ConvertDisplaced(disp);

  // ── multi-union ──────────────────────────────────────────
  if (auto *multi = dynamic_cast<G4MultiUnion *>(solid))
    return ConvertMultiUnion(multi);

  // ── fallback: tessellated solids and all other types ─────
  TopoDS_Shape fallback = ConvertViaPolyhedron(solid);
  if (!fallback.IsNull())
    return fallback;

  std::cout << "Unsupported solid type: " << solid->GetEntityType()
            << std::endl;
  return TopoDS_Shape();
}

// ============================================================
// ConvertViaPolyhedron: facets of a G4TessellatedSolid, or of
// G4VSolid::GetPolyhedron() for any other type, sewn by
// SewFacetsToSolid. Curved faces are approximated.
// ============================================================

TopoDS_Shape SolidConverter::ConvertViaPolyhedron(G4VSolid *solid) {
  if (!solid)
    return TopoDS_Shape();

  // ── G4TessellatedSolid: exact CAD facets, no approximation ──
  if (auto *tess = dynamic_cast<G4TessellatedSolid *>(solid)) {
    std::vector<std::vector<gp_Pnt>> facets;
    for (int i = 0; i < tess->GetNumberOfFacets(); ++i) {
      const G4VFacet *f = tess->GetFacet(i);
      if (!f || f->GetNumberOfVertices() < 3)
        continue;
      std::vector<gp_Pnt> pts;
      for (int k = 0; k < f->GetNumberOfVertices(); ++k) {
        G4ThreeVector p = f->GetVertex(k);
        pts.emplace_back(p.x() / mm, p.y() / mm, p.z() / mm);
      }
      facets.push_back(std::move(pts));
    }
    return SewFacetsToSolid(facets, solid->GetName());
  }

  // ── General case: G4Polyhedron tessellation ──────────────
  G4Polyhedron::SetNumberOfRotationSteps(48);
  G4Polyhedron *poly = solid->GetPolyhedron();
  G4Polyhedron::SetNumberOfRotationSteps(24);
  if (!poly) {
    std::cout << "ConvertViaPolyhedron: no G4Polyhedron for "
              << solid->GetEntityType() << std::endl;
    return TopoDS_Shape();
  }

  // GetNextFacet fills nodes[0..n-1] (n = 3 or 4) and returns false for
  // the last facet, which is processed as well
  std::vector<std::vector<gp_Pnt>> facets;
  G4int nVerts;
  G4Point3D nodes[4];
  while (true) {
    G4bool notLast = poly->GetNextFacet(nVerts, nodes);
    std::vector<gp_Pnt> pts;
    for (int k = 0; k < nVerts; ++k)
      pts.emplace_back(nodes[k].x() / mm, nodes[k].y() / mm, nodes[k].z() / mm);
    facets.push_back(std::move(pts));
    if (!notLast)
      break;
  }
  return SewFacetsToSolid(facets, solid->GetName());
}

// ============================================================
// G4Polycone and G4GenericPolycone — revolve the (r, z) outline
//
// Both store their cross section as the closed polygon of (r, z) corners
// that Geant4 navigates, whichever constructor was used (template: the
// two classes share no base class with these getters).
//
// The polygon becomes a planar FACE in the xz plane, whose revolution is
// a closed SOLID. (Revolving only the wire would give a shell, which
// Booleans cannot cut properly.) Consecutive duplicate corners are
// dropped; edges on the axis collapse during the revolve. A partial
// polycone is revolved by dphi from phi = 0, then rotated by sphi.
// ============================================================

template <class PolyconeT>
TopoDS_Shape SolidConverter::ConvertPolycone(PolyconeT *solid) {
  constexpr double kTwoPi = 2.0 * 3.14159265358979323846;
  constexpr double kTol = 1e-9; // mm

  std::vector<gp_Pnt> pts;
  for (int i = 0; i < solid->GetNumRZCorner(); ++i) {
    auto c = solid->GetCorner(i);
    gp_Pnt p(c.r / mm, 0.0, c.z / mm);
    if (!pts.empty() && pts.back().Distance(p) < kTol)
      continue;
    pts.push_back(p);
  }
  while (pts.size() > 1 && pts.front().Distance(pts.back()) < kTol)
    pts.pop_back();
  if (pts.size() < 3) {
    std::cout << "ConvertPolycone: degenerate outline of " << solid->GetName()
              << " (" << pts.size() << " distinct corners)" << std::endl;
    return TopoDS_Shape();
  }

  BRepBuilderAPI_MakePolygon polygon;
  for (const auto &p : pts)
    polygon.Add(p);
  polygon.Close();
  if (!polygon.IsDone()) {
    std::cout << "ConvertPolycone: cannot build the outline of "
              << solid->GetName() << std::endl;
    return TopoDS_Shape();
  }

  BRepBuilderAPI_MakeFace face(polygon.Wire(), Standard_True);
  if (!face.IsDone()) {
    std::cout << "ConvertPolycone: outline of " << solid->GetName()
              << " is not a valid planar face" << std::endl;
    return TopoDS_Shape();
  }

  double sphi = solid->GetStartPhi();
  double dphi = solid->GetEndPhi() - sphi;
  bool full = (dphi <= 0.0) || (dphi >= kTwoPi - 1e-9);
  gp_Ax1 axis(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1));
  BRepPrimAPI_MakeRevol revol(face.Face(), axis, full ? kTwoPi : dphi);
  if (!revol.IsDone()) {
    std::cout << "ConvertPolycone: revolution of " << solid->GetName()
              << " failed" << std::endl;
    return TopoDS_Shape();
  }

  // a clockwise outline gives an inside-out solid (negative volume)
  TopoDS_Shape shape = revol.Shape();
  GProp_GProps props;
  BRepGProp::VolumeProperties(shape, props);
  if (props.Mass() < 0.0)
    shape.Reverse();

  if (!full && std::abs(sphi) > 0.0) {
    gp_Trsf rot;
    rot.SetRotation(axis, sphi);
    shape = BRepBuilderAPI_Transform(shape, rot, Standard_True).Shape();
  }
  return shape;
}

template TopoDS_Shape SolidConverter::ConvertPolycone(G4Polycone *);
template TopoDS_Shape SolidConverter::ConvertPolycone(G4GenericPolycone *);

// ============================================================
// G4Ellipsoid — unit sphere scaled to the semi-axes, cut in z
//
// The non-uniform scaling (gp_GTrsf) turns the sphere into a rational
// B-spline surface, which is exact; the result is a closed solid.
// GetZBottomCut()/GetZTopCut() are the effective cuts (Geant4 already
// clamped them to [-dz, dz]). A side is only cut if its cut lies inside
// the ellipsoid; a box just touching the pole is a needless degeneracy.
// ============================================================

TopoDS_Shape SolidConverter::ConvertEllipsoid(G4Ellipsoid *solid) {
  const double dx = solid->GetDx() / mm;
  const double dy = solid->GetDy() / mm;
  const double dz = solid->GetDz() / mm;
  const double zb = solid->GetZBottomCut() / mm;
  const double zt = solid->GetZTopCut() / mm;
  constexpr double kTol = 1e-9; // mm

  gp_GTrsf scale;
  scale.SetValue(1, 1, dx);
  scale.SetValue(2, 2, dy);
  scale.SetValue(3, 3, dz);
  BRepBuilderAPI_GTransform stretch(BRepPrimAPI_MakeSphere(1.0).Shape(), scale,
                                    Standard_True);
  if (!stretch.IsDone()) {
    std::cout << "ConvertEllipsoid: scaling the sphere failed for "
              << solid->GetName() << std::endl;
    return TopoDS_Shape();
  }
  TopoDS_Shape shape = stretch.Shape();

  bool cut_bottom = zb > -dz + kTol;
  bool cut_top = zt < dz - kTol;
  if (!cut_bottom && !cut_top)
    return shape;

  // box reaching past the ellipsoid in x, y and on the uncut side in z
  const double margin = 1.0; // mm
  gp_Pnt lo(-dx - margin, -dy - margin, cut_bottom ? zb : -dz - margin);
  gp_Pnt hi(dx + margin, dy + margin, cut_top ? zt : dz + margin);
  BRepAlgoAPI_Common common(shape, BRepPrimAPI_MakeBox(lo, hi).Shape());
  common.Build();
  if (!common.IsDone() || common.Shape().IsNull()) {
    std::cout << "ConvertEllipsoid: z cuts failed for " << solid->GetName()
              << std::endl;
    return TopoDS_Shape();
  }
  return common.Shape();
}

// ============================================================
// G4Torus
// ============================================================

TopoDS_Shape SolidConverter::ConvertTorus(G4Torus *solid) {
  double rmin = solid->GetRmin() / mm;
  double rmax = solid->GetRmax() / mm;
  double rtor = solid->GetRtor() / mm;
  double sphi = solid->GetSPhi();
  double dphi = solid->GetDPhi();
  constexpr double kTwoPi = 2.0 * 3.14159265358979323846;
  bool full = (dphi >= kTwoPi - 1e-9);
  gp_Ax2 ax(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1),
            gp_Dir(std::cos(sphi), std::sin(sphi), 0.0));
  auto make_torus = [&](double r) -> TopoDS_Shape {
    return full ? BRepPrimAPI_MakeTorus(ax, rtor, r).Shape()
                : BRepPrimAPI_MakeTorus(ax, rtor, r, dphi).Shape();
  };
  TopoDS_Shape outer = make_torus(rmax);
  if (rmin <= 0.0)
    return outer;
  return BRepAlgoAPI_Cut(outer, make_torus(rmin));
}

// ============================================================
// union
// ============================================================

TopoDS_Shape SolidConverter::ConvertUnion(G4UnionSolid *solid) {
  // Failures give a null shape with a message (the volume is skipped
  // visibly), as in ConvertMultiUnion. One part alone would lose
  // geometry; a compound of both overlapping parts is no valid solid
  // (every Boolean on it is undefined, inner faces become interfaces).
  TopoDS_Shape part[2];
  for (int i = 0; i < 2; ++i) {
    part[i] = Convert(solid->GetConstituentSolid(i));
    if (part[i].IsNull()) {
      std::cout << "ConvertUnion: constituent " << i << " of "
                << solid->GetName() << " could not be converted" << std::endl;
      return TopoDS_Shape();
    }
  }

  BRepAlgoAPI_Fuse fuse(part[0], part[1]);
  fuse.SetFuzzyValue(1e-4);
  fuse.Build();
  if (!fuse.IsDone() || fuse.Shape().IsNull()) {
    std::cout << "ConvertUnion: fusing the constituents of " << solid->GetName()
              << " failed" << std::endl;
    return TopoDS_Shape();
  }
  return fuse.Shape();
}

// ============================================================
// subtraction
// ============================================================

TopoDS_Shape SolidConverter::ConvertSubtraction(G4SubtractionSolid *solid) {
  auto left = Convert(solid->GetConstituentSolid(0));
  auto right = Convert(solid->GetConstituentSolid(1));

  // a failed subtrahend or cut leaves the base shape uncut
  if (left.IsNull())
    return TopoDS_Shape();
  if (right.IsNull())
    return left;

  BRepAlgoAPI_Cut cut(left, right);
  cut.SetFuzzyValue(1e-4);
  cut.Build();
  if (!cut.IsDone() || cut.Shape().IsNull())
    return left; // return uncut base rather than null
  return cut.Shape();
}

// ============================================================
// intersection
// ============================================================

TopoDS_Shape SolidConverter::ConvertIntersection(G4IntersectionSolid *solid) {
  auto left = Convert(solid->GetConstituentSolid(0));
  auto right = Convert(solid->GetConstituentSolid(1));
  if (left.IsNull() || right.IsNull())
    return TopoDS_Shape();
  BRepAlgoAPI_Common common(left, right);
  common.SetFuzzyValue(1e-4);
  common.Build();
  if (!common.IsDone() || common.Shape().IsNull())
    return TopoDS_Shape();
  return common.Shape();
}

// ============================================================
// displaced solid
// ============================================================

TopoDS_Shape SolidConverter::ConvertDisplaced(G4DisplacedSolid *solid) {
  auto *child = solid->GetConstituentMovedSolid();
  auto shape = Convert(child);
  if (shape.IsNull())
    return TopoDS_Shape();
  gp_Trsf trsf =
      BuildTransform(solid->GetObjectRotation(), solid->GetObjectTranslation());
  return shape.Moved(TopLoc_Location(trsf));
}
// ============================================================
// G4MultiUnion — convert and place every constituent, fuse all in one
// Boolean, merge the coplanar faces left where constituents meet. (The
// polyhedron fallback would give a faceted shell that other Booleans
// cannot cut.)
// ============================================================

TopoDS_Shape SolidConverter::ConvertMultiUnion(G4MultiUnion *solid) {
  TopTools_ListOfShape parts;
  for (int i = 0; i < solid->GetNumberOfSolids(); ++i) {
    TopoDS_Shape part = Convert(solid->GetSolid(i));
    if (part.IsNull()) {
      std::cout << "ConvertMultiUnion: constituent " << i << " of "
                << solid->GetName() << " could not be converted" << std::endl;
      return TopoDS_Shape();
    }
    const G4Transform3D &t = solid->GetTransformation(i);
    gp_Trsf trsf = BuildTransform(t.getRotation(), t.getTranslation());
    parts.Append(part.Moved(TopLoc_Location(trsf)));
  }
  if (parts.IsEmpty())
    return TopoDS_Shape();
  if (parts.Extent() == 1)
    return parts.First();

  TopTools_ListOfShape args, tools;
  args.Append(parts.First());
  for (auto it = ++parts.cbegin(); it != parts.cend(); ++it)
    tools.Append(*it);
  BRepAlgoAPI_Fuse fuse;
  fuse.SetArguments(args);
  fuse.SetTools(tools);
  fuse.SetFuzzyValue(1e-4);
  fuse.Build();
  if (!fuse.IsDone() || fuse.Shape().IsNull()) {
    std::cout << "ConvertMultiUnion: fusing the constituents of "
              << solid->GetName() << " failed" << std::endl;
    return TopoDS_Shape();
  }

  ShapeUpgrade_UnifySameDomain unify(fuse.Shape(), Standard_True, Standard_True,
                                     Standard_False);
  unify.Build();
  return unify.Shape().IsNull() ? fuse.Shape() : unify.Shape();
}

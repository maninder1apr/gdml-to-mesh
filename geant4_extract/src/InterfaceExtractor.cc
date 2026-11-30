#include "InterfaceExtractor.hh"

#include <OpticalInterface.hh>
#include <VolumeInstance.hh>

#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>

#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>

#include <BRepClass3d.hxx>
#include <BRepTools.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>

#include <TopAbs_Orientation.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ListOfShape.hxx>

#include <Message_Alert.hxx>
#include <Message_Gravity.hxx>
#include <Message_ListOfAlert.hxx>
#include <Message_Report.hxx>

#include <BRepAdaptor_Surface.hxx>
#include <BRepGProp.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>

#include <BRepClass3d_SolidClassifier.hxx>

#include <ShapeUpgrade_UnifySameDomain.hxx>

#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <Geom_Plane.hxx>
#include <Geom_Surface.hxx>

#include <TopoDS_Vertex.hxx>

#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using json = nlohmann::json;

// ============================================================
// HasRealSurface — at least one face and a total area above
// `area_floor_mm2` (an empty compound is not null, and touching
// shapes give edge-only or zero-area results)
// ============================================================

static bool HasRealSurface(const TopoDS_Shape &s, double area_floor_mm2) {
  if (s.IsNull())
    return false;

  TopExp_Explorer exp(s, TopAbs_FACE);
  if (!exp.More())
    return false; // empty COMPOUND → 0 faces

  GProp_GProps props;
  BRepGProp::SurfaceProperties(s, props);
  return props.Mass() > area_floor_mm2;
}

// ============================================================
// NormalPointsInto — true if the oriented normal in the middle of
// the first face of `boundary`, stepped 0.1 µm along, ends inside
// `classifyAgainst`. `ok` is false if there is no face or normal.
// ============================================================

// Loading a classifier indexes the whole target shape, and many
// interfaces are classified against the same shape (e.g. a mother with
// many daughters), so loaded classifiers are cached per target.
// thread_local: a classifier must not be used by two threads at once.
static BRepClass3d_SolidClassifier &
CachedClassifierFor(const TopoDS_Shape &target) {
  thread_local std::unordered_map<const void *, BRepClass3d_SolidClassifier>
      tlCache;
  const void *key = target.TShape().get();
  auto it = tlCache.find(key);
  if (it != tlCache.end())
    return it->second;
  // constructed in place: the classifier is neither copyable nor movable
  BRepClass3d_SolidClassifier &clf = tlCache[key];
  clf.Load(target);
  return clf;
}

static bool NormalPointsInto(const TopoDS_Shape &boundary,
                             const TopoDS_Shape &classifyAgainst, bool &ok) {
  ok = false;

  TopExp_Explorer exp(boundary, TopAbs_FACE);
  if (!exp.More())
    return false;

  TopoDS_Face face = TopoDS::Face(exp.Current());
  BRepAdaptor_Surface surf(face);

  // bounds of the trimmed face, not of the underlying surface
  double u1, u2, v1, v2;
  BRepTools::UVBounds(face, u1, u2, v1, v2);
  double u = 0.5 * (u1 + u2);
  double v = 0.5 * (v1 + v2);

  BRepLProp_SLProps props(surf, u, v, 1, 1e-7);
  if (!props.IsNormalDefined())
    return false;

  gp_Pnt pt;
  surf.D0(u, v, pt);
  gp_Dir n = props.Normal();

  // BRepLProp ignores the orientation of the face
  if (face.Orientation() == TopAbs_REVERSED)
    n.Reverse();

  constexpr double eps = 1e-4; // 0.1 µm in mm
  gp_Pnt test(pt.X() + eps * n.X(), pt.Y() + eps * n.Y(), pt.Z() + eps * n.Z());

  BRepClass3d_SolidClassifier &clf = CachedClassifierFor(classifyAgainst);
  clf.Perform(test, 1e-7);

  ok = true;
  return clf.State() == TopAbs_IN;
}

// ============================================================
// Orientation results: normals point from inside toward outside.
// ============================================================

struct OrientResult {
  TopoDS_Shape boundary;
  const VolumeInstance *inside;
  const VolumeInstance *outside;
};

// ============================================================
// OrientInterfaceClassifier — sibling↔sibling case.
//
// The volume the normal points into is lv_outside. A detector must
// be lv_inside: if it is not, the boundary is reversed and the
// labels are swapped.
// ============================================================

static OrientResult OrientInterfaceClassifier(const TopoDS_Shape &boundary,
                                              const VolumeInstance &A,
                                              const VolumeInstance &B,
                                              bool A_is_detector,
                                              bool B_is_detector) {
  bool ok = false;
  bool test_in_B = NormalPointsInto(boundary, B.shape, ok);
  if (!ok)
    return {boundary, &A, &B}; // fallback

  const VolumeInstance *vol_in = test_in_B ? &A : &B;
  const VolumeInstance *vol_out = test_in_B ? &B : &A;

  if (!A_is_detector && !B_is_detector)
    return {boundary, vol_in, vol_out};

  bool detector_is_inside =
      (A_is_detector && vol_in == &A) || (B_is_detector && vol_in == &B);

  if (detector_is_inside)
    return {boundary, vol_in, vol_out};

  // Detector ended up as lv_outside → flip mesh, swap labels.
  TopoDS_Shape flipped = boundary;
  flipped.Reverse();
  return {flipped, vol_out, vol_in};
}

// ============================================================
// OrientInterfaceForced — mother↔daughter (containment) case.
//
// The daughter is lv_inside, the mother lv_outside; the boundary is
// reversed if its normal does not point into the mother.
// ============================================================

static OrientResult OrientInterfaceForced(const TopoDS_Shape &boundary,
                                          const VolumeInstance &daughter,
                                          const VolumeInstance &mother) {
  bool ok = false;
  bool points_into_mother = NormalPointsInto(boundary, mother.shape, ok);

  TopoDS_Shape oriented = boundary;
  if (ok && !points_into_mother)
    oriented.Reverse();

  return {oriented, &daughter, &mother};
}

// ============================================================
// EnlargedBox — bbox enlarged by `gap`, so that touching shapes
// pass the box test
// ============================================================

static Bnd_Box EnlargedBox(const TopoDS_Shape &s, double gap) {
  Bnd_Box b;
  BRepBndLib::Add(s, b);
  b.Enlarge(gap);
  return b;
}

// ============================================================
// VolCache — per volume, computed once for all pair tests: bbox,
// faces and per-face bbox, the boxes enlarged by fuzzy_mm so they
// never reject a pair the fuzzy Boolean would treat as touching.
//
// fuzzy_mm is ONE fixed value, not scaled with the size of the
// shapes: it is bounded by the thinnest layer or gap in the model.
// A size-scaled tolerance makes a thin coating "flush" with the
// volume it encloses, which then takes over the coating's whole
// outer surface.
// ============================================================

struct VolCache {
  Bnd_Box box; // enlarged by fuzzy_mm
  std::vector<TopoDS_Face> faces;
  std::vector<Bnd_Box> faceBox; // each enlarged by fuzzy_mm
};

// ============================================================
// FacesMayTouch — cheap test before the expensive face-on-face
// Common; false only if the faces cannot share a patch:
//   1. both planar (e.g. all faces of tessellated solids): exact;
//      the planes must be (anti-)parallel and within fuzzy_mm
//   2. one planar, one curved: some vertex of the planar face must
//      lie within fuzzy_mm of the curved surface
//   3. both curved: always true
// ============================================================

static bool FacesMayTouch(const TopoDS_Face &fa, const TopoDS_Face &fb,
                          double fuzzy_mm) {
  Handle(Geom_Surface) sa = BRep_Tool::Surface(fa);
  Handle(Geom_Surface) sb = BRep_Tool::Surface(fb);
  Handle(Geom_Plane) pa = Handle(Geom_Plane)::DownCast(sa);
  Handle(Geom_Plane) pb = Handle(Geom_Plane)::DownCast(sb);

  if (!pa.IsNull() && !pb.IsNull()) {
    // 1. both planar
    const gp_Dir na =
        pa->Pln().Axis().Direction(); // copy: Pln() is a temporary
    const gp_Dir nb = pb->Pln().Axis().Direction();

    // normals must be parallel or anti-parallel within a small angular
    // tolerance (coplanar faces can be wound either direction depending
    // on which solid "owns" them)
    double dot = na.Dot(nb);
    constexpr double kAngTol = 1e-3;
    if (std::abs(std::abs(dot) - 1.0) > kAngTol)
      return false;

    // planes must sit at (nearly) the same offset along that normal
    double dist = pb->Pln().Distance(pa->Pln().Location());
    return dist <= fuzzy_mm;
  }

  if (pa.IsNull() == pb.IsNull())
    return true; // both curved (or somehow both null) -- can't cheaply decide

  // 2. one planar, one curved
  const TopoDS_Face &planarFace = pa.IsNull() ? fb : fa;
  const Handle(Geom_Surface) &curvedSurf = pa.IsNull() ? sa : sb;

  bool sampled_any = false;
  for (TopExp_Explorer ve(planarFace, TopAbs_VERTEX); ve.More(); ve.Next()) {
    gp_Pnt p = BRep_Tool::Pnt(TopoDS::Vertex(ve.Current()));
    GeomAPI_ProjectPointOnSurf proj(p, curvedSurf);
    sampled_any = true;
    if (proj.NbPoints() > 0 && proj.LowerDistance() <= fuzzy_mm)
      return true; // at least one vertex close enough -- can't rule out
  }

  return !sampled_any; // no vertex (should not happen): do the real check
}

// ============================================================
// BuildBoolean — run a Boolean operation once (the two-shape
// constructors would already build it), with fuzzy value, and
// non-destructively (the inputs are shared with other threads; a
// Boolean may otherwise e.g. raise their tolerances).
//
// Arguments and tools are lists. Each entry must be free of
// self-interference: sub-shapes of one entry that touch must share
// topology, otherwise the result is undefined even if Build()
// succeeds (BOPAlgo_AlertSelfInterferingShape). Faces from different
// Booleans share no topology, so a compound of patches is passed as
// one face per entry (FacesOf); separate entries may interfere.
//
// OCC's alerts are counted per type (summary at the end of Extract);
// errors and self-interference are also printed where they occur.
// ============================================================

static std::map<std::string, long> g_boolean_alerts; // alert type -> count

static void ResetBooleanAlerts() { g_boolean_alerts.clear(); }

static void PrintBooleanAlerts() {
  if (g_boolean_alerts.empty())
    return;
  std::cout << "Alerts of OCC Boolean operations (type: count):\n";
  for (const auto &kv : g_boolean_alerts)
    std::cout << "  " << kv.first << ": " << kv.second << "\n";
}

// every face of `s` as a list entry of its own
static TopTools_ListOfShape FacesOf(const TopoDS_Shape &s) {
  TopTools_ListOfShape faces;
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    faces.Append(e.Current());
  return faces;
}

static TopTools_ListOfShape ListOf(const TopoDS_Shape &s) {
  TopTools_ListOfShape list;
  list.Append(s);
  return list;
}

template <class BooleanOp>
static void BuildBoolean(BooleanOp &op, const TopTools_ListOfShape &arguments,
                         const TopTools_ListOfShape &tools, double fuzzy_mm,
                         const std::string &context) {
  op.SetArguments(arguments);
  op.SetTools(tools);
  op.SetFuzzyValue(fuzzy_mm);
  op.SetNonDestructive(Standard_True);
  op.Build();

  const Handle(Message_Report) &report = op.GetReport();
  if (report.IsNull())
    return;
  std::vector<std::string> serious; // reported where they happen
  std::map<std::string, long> seen;
  for (Message_Gravity g : {Message_Warning, Message_Fail}) {
    for (const Handle(Message_Alert) & alert : report->GetAlerts(g)) {
      std::string name = alert->GetMessageKey();
      ++seen[name];
      if (g == Message_Fail || name == "BOPAlgo_AlertSelfInterferingShape")
        serious.push_back(name);
    }
  }
  if (seen.empty())
    return;
#pragma omp critical(boolean_alerts)
  {
    for (const auto &kv : seen)
      g_boolean_alerts[kv.first] += kv.second;
    if (!serious.empty()) {
      std::sort(serious.begin(), serious.end());
      serious.erase(std::unique(serious.begin(), serious.end()), serious.end());
      std::cout << "  [WARN] Boolean in " << context << ":";
      for (const auto &n : serious)
        std::cout << " " << n;
      std::cout << "\n";
    }
  }
}

// two single shapes (faces of volumes: free of self-interference)
template <class BooleanOp>
static void BuildBoolean(BooleanOp &op, const TopoDS_Shape &argument,
                         const TopoDS_Shape &tool, double fuzzy_mm,
                         const std::string &context) {
  BuildBoolean(op, ListOf(argument), ListOf(tool), fuzzy_mm, context);
}

// ============================================================
// FindSharedFaces — coincident patches of two shapes: a fuzzy
// face-on-face Common for every face pair that passes the box test
// and FacesMayTouch. Returns the patches with real area as one
// compound, or a null shape. For shapes without a VolCache.
// ============================================================

static TopoDS_Shape FindSharedFaces(const TopoDS_Shape &solidA,
                                    const TopoDS_Shape &solidB, double fuzzy_mm,
                                    double area_floor_mm2) {
  std::vector<TopoDS_Face> facesA, facesB;
  std::vector<Bnd_Box> boxA, boxB;

  for (TopExp_Explorer e(solidA, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    facesA.push_back(f);
    boxA.push_back(EnlargedBox(f, fuzzy_mm));
  }
  for (TopExp_Explorer e(solidB, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    facesB.push_back(f);
    boxB.push_back(EnlargedBox(f, fuzzy_mm));
  }

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  bool any = false;

  for (size_t a = 0; a < facesA.size(); ++a) {
    for (size_t b = 0; b < facesB.size(); ++b) {

      if (boxA[a].IsOut(boxB[b]))
        continue; // face-level cull

      if (!FacesMayTouch(facesA[a], facesB[b], fuzzy_mm))
        continue; // geometry-level cull -- see FacesMayTouch

      BRepAlgoAPI_Common common;
      BuildBoolean(common, facesA[a], facesB[b], fuzzy_mm, "FindSharedFaces");
      if (!common.IsDone())
        continue;

      TopoDS_Shape r = common.Shape();
      if (!HasRealSurface(r, area_floor_mm2))
        continue;

      builder.Add(out, r);
      any = true;
    }
  }

  return any ? TopoDS_Shape(out) : TopoDS_Shape();
}

// ============================================================
// FindSharedFacesCached — FindSharedFaces on precomputed faces and
// face boxes (VolCache)
// ============================================================

static TopoDS_Shape FindSharedFacesCached(
    const std::vector<TopoDS_Face> &facesA, const std::vector<Bnd_Box> &boxA,
    const std::vector<TopoDS_Face> &facesB, const std::vector<Bnd_Box> &boxB,
    double fuzzy_mm, double area_floor_mm2) {
  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  bool any = false;

  for (size_t a = 0; a < facesA.size(); ++a) {
    for (size_t b = 0; b < facesB.size(); ++b) {

      if (boxA[a].IsOut(boxB[b]))
        continue; // face-level cull

      if (!FacesMayTouch(facesA[a], facesB[b], fuzzy_mm))
        continue; // geometry-level cull -- see FacesMayTouch

      BRepAlgoAPI_Common common;
      BuildBoolean(common, facesA[a], facesB[b], fuzzy_mm, "FindSharedFaces");
      if (!common.IsDone())
        continue;

      TopoDS_Shape r = common.Shape();
      if (!HasRealSurface(r, area_floor_mm2))
        continue;

      builder.Add(out, r);
      any = true;
    }
  }

  return any ? TopoDS_Shape(out) : TopoDS_Shape();
}

// ============================================================
// ToFaceCompound — the faces of a shape as a compound (a solid as
// boundary would be skipped by SurfaceMesher as volumetric)
// ============================================================

static TopoDS_Shape ToFaceCompound(const TopoDS_Shape &s) {
  if (s.ShapeType() == TopAbs_COMPOUND)
    return s;

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);
  for (TopExp_Explorer e(s, TopAbs_FACE); e.More(); e.Next())
    builder.Add(out, e.Current());
  return out;
}

// ============================================================
// UnifyCoplanarFaces — merge connected faces on the same surface
// (returns the input if that fails).
//
// Tessellated solids consist of many small planar faces. The
// face-by-face Cut of SubtractPatches is robust for few large
// coplanar faces; with many small triangles on both sides it
// reported success while removing only a fraction of the overlap.
// (Relaxed tolerances, to also merge nearly coplanar facets, made
// it worse.)
// ============================================================

static TopoDS_Shape UnifyCoplanarFaces(const TopoDS_Shape &s) {
  if (s.IsNull())
    return s;
  try {
    ShapeUpgrade_UnifySameDomain unify(s, /*UnifyEdges=*/true,
                                       /*UnifyFaces=*/true,
                                       /*ConcatBSplines=*/false);
    unify.Build();
    TopoDS_Shape result = unify.Shape();
    if (!result.IsNull())
      return result;
  } catch (...) {
  }
  return s;
}

// ============================================================
// SubtractPatches — cut `patches` out of `boundary_raw`, so that
// every surface region belongs to exactly one interface.
//
// Face by face (a coplanar 2D Cut; a single Cut of the whole shape
// fails on some inputs), always exactly. A face is never kept or
// dropped whole by its covered fraction: dropped, it leaves a hole;
// kept, the overlap is covered by two interfaces of different
// media. A face whose Cut fails is kept, with a warning.
// ============================================================

static TopoDS_Shape SubtractPatches(const TopoDS_Shape &boundary_raw,
                                    const std::vector<TopoDS_Shape> &patches,
                                    double fuzzy_mm, double area_floor_mm2,
                                    int iface_id, bool &warned) {
  if (patches.empty())
    return ToFaceCompound(boundary_raw); // nothing to cut

  // see UnifyCoplanarFaces
  TopoDS_Shape boundary = UnifyCoplanarFaces(boundary_raw);

  // sanity check: patches should not overlap each other (the same
  // region would be claimed by two neighbours)
  if (patches.size() > 1) {
    std::vector<Bnd_Box> patchBox(patches.size());
    std::vector<double> patchArea(patches.size());
    for (size_t k = 0; k < patches.size(); ++k) {
      patchBox[k] = EnlargedBox(patches[k], fuzzy_mm);
      GProp_GProps pp;
      BRepGProp::SurfaceProperties(patches[k], pp);
      patchArea[k] = pp.Mass();
    }
    int suspicious = 0;
    for (size_t i = 0; i < patches.size(); ++i) {
      for (size_t j = i + 1; j < patches.size(); ++j) {
        if (patchBox[i].IsOut(patchBox[j]))
          continue;
        BRepAlgoAPI_Common common;
        BuildBoolean(common, FacesOf(patches[i]), FacesOf(patches[j]), fuzzy_mm,
                     "patch overlap check of interface " +
                         std::to_string(iface_id));
        if (!common.IsDone())
          continue;
        GProp_GProps op;
        BRepGProp::SurfaceProperties(common.Shape(), op);
        double overlap_area = op.Mass();
        // only a large overlap counts, not a shared edge
        if (overlap_area > 0.5 * std::min(patchArea[i], patchArea[j]))
          ++suspicious;
      }
    }
    if (suspicious > 0 && !warned) {
      std::cout << "  [WARN] interface " << iface_id << ": " << suspicious
                << " sibling-contact patch pair(s) suspiciously overlap "
                   "each other (possible double-counted contact)\n";
      warned = true;
    }
  }

  std::vector<TopoDS_Face> subfaces;
  std::vector<Bnd_Box> subbox;
  double sum_patch_area = 0.0;
  for (const auto &patch : patches) {
    TopoDS_Shape unified_patch = UnifyCoplanarFaces(patch);
    GProp_GProps pp;
    BRepGProp::SurfaceProperties(unified_patch, pp);
    sum_patch_area += pp.Mass();
    for (TopExp_Explorer pe(unified_patch, TopAbs_FACE); pe.More(); pe.Next()) {
      TopoDS_Face pf = TopoDS::Face(pe.Current());
      subfaces.push_back(pf);
      subbox.push_back(EnlargedBox(pf, fuzzy_mm));
    }
  }

  BRep_Builder builder;
  TopoDS_Compound out;
  builder.MakeCompound(out);

  double removed_area = 0.0; // how much surface the cuts actually removed

  for (TopExp_Explorer e(boundary, TopAbs_FACE); e.More(); e.Next()) {
    TopoDS_Face f = TopoDS::Face(e.Current());
    Bnd_Box fb = EnlargedBox(f, fuzzy_mm);

    // patch faces whose box overlaps this face, one tool each (see
    // BuildBoolean); those that only touch it (e.g. along an edge)
    // remove nothing
    TopTools_ListOfShape local;
    for (size_t k = 0; k < subfaces.size(); ++k) {
      if (fb.IsOut(subbox[k]))
        continue;
      local.Append(subfaces[k]);
    }
    const bool hasLocal = !local.IsEmpty();

    if (!hasLocal) {
      builder.Add(out, f); // nothing to cut from this face
      continue;
    }

    GProp_GProps fprops;
    BRepGProp::SurfaceProperties(f, fprops);
    double orig_area = fprops.Mass();

    BRepAlgoAPI_Cut cut;
    BuildBoolean(cut, ListOf(f), local, fuzzy_mm,
                 "SubtractPatches of interface " + std::to_string(iface_id));

    if (!cut.IsDone()) {
      // keep the whole face (possible double coverage)
      builder.Add(out, f);
      if (!warned) {
        std::cout << "  [WARN] interface " << iface_id
                  << ": coplanar Cut failed; keeping full face "
                     "(possible double coverage)\n";
        warned = true;
      }
      continue;
    }

    TopoDS_Shape rem = cut.Shape();
    if (rem.IsNull()) { // fully covered
      removed_area += orig_area;
      continue;
    }

    GProp_GProps rprops;
    BRepGProp::SurfaceProperties(rem, rprops);
    double rem_area = rprops.Mass();
    removed_area += (orig_area - rem_area);

    if (rem_area <= area_floor_mm2)
      continue; // fully covered

    for (TopExp_Explorer ce(rem, TopAbs_FACE); ce.More(); ce.Next())
      builder.Add(out, TopoDS::Face(ce.Current()));
  }

  // sanity check over all faces: the cuts should remove the area of all
  // patches, otherwise some overlap was missed. Relative tolerance (1 %):
  // on curved faces the removed area falls slightly short of the patch
  // area. (A check per face would fail on faces that only touch a patch.)
  double agg_tol = std::max(area_floor_mm2, 0.01 * sum_patch_area);
  if (removed_area < sum_patch_area - agg_tol && !warned) {
    std::cout << "  [WARN] interface " << iface_id << ": subtracted "
              << removed_area << " mm² but siblings share " << sum_patch_area
              << " mm² (possible double coverage)\n";
    warned = true;
  }

  // the independent per-face cuts can split one connected remainder into
  // fragments: merge them again
  return UnifyCoplanarFaces(out);
}

// ============================================================
// Extract
// ============================================================

void InterfaceExtractor::Extract(
    DetectorAssembly &assembly,
    const std::map<std::string, int> &optical_detectors, double fuzzy_mm) {
  auto &volumes = assembly.volumes;

  // Nested parallelism: the loop over the groups of a level is the outer
  // parallel region, the loops over sibling pairs and daughters of a
  // group the inner ones. With one active level the inner loops run
  // serially inside the outer one (no N*N threads).
  omp_set_max_active_levels(1);

  constexpr double kAreaFloor = 1e-6; // mm² — reject degenerate patches
  ResetBooleanAlerts();

  std::cout << "\nChecking interfaces (fuzzy = " << fuzzy_mm << " mm)...\n"
            << std::endl;

  // --------------------------------------------------------
  // index maps (volumes[k].id need not equal k); children_of is
  // ordered for a deterministic processing order
  // --------------------------------------------------------

  std::unordered_map<uint64_t, size_t> id_to_index;
  for (size_t i = 0; i < volumes.size(); ++i)
    id_to_index[volumes[i].id] = i;

  std::map<uint64_t, std::vector<size_t>> children_of;
  for (size_t i = 0; i < volumes.size(); ++i)
    children_of[volumes[i].mother_id].push_back(i);

  // --------------------------------------------------------
  // VolCache per volume, indexed like `volumes`
  // --------------------------------------------------------

  std::vector<VolCache> cache(volumes.size());
  for (size_t i = 0; i < volumes.size(); ++i) {
    BRepBndLib::Add(volumes[i].shape, cache[i].box);
    cache[i].box.Enlarge(fuzzy_mm);
    for (TopExp_Explorer e(volumes[i].shape, TopAbs_FACE); e.More(); e.Next()) {
      TopoDS_Face f = TopoDS::Face(e.Current());
      Bnd_Box b;
      BRepBndLib::Add(f, b);
      b.Enlarge(fuzzy_mm);
      cache[i].faces.push_back(f);
      cache[i].faceBox.push_back(std::move(b));
    }
  }

  // shared sibling patches accumulated per daughter VOLUME id, to be
  // cut out of the corresponding mother↔daughter boundaries
  std::unordered_map<uint64_t, std::vector<TopoDS_Shape>> shared_per_daughter;

  // emitted interfaces per volume id (both sides), e.g. for steal_for
  std::unordered_map<uint64_t, std::vector<int>> interfaces_of_volume;

  auto is_det = [&](const VolumeInstance &v) {
    return optical_detectors.count(v.name) > 0;
  };

  // --------------------------------------------------------
  // Hidden interfaces. Volumes of the same material have no optical
  // boundary (G4OpBoundaryProcess ignores such steps), so no interface
  // between them is written. Their contact is still kept as a HIDDEN
  // interface if one of them has daughters, because a flush daughter
  // can only take over ("steal") a region that exists as an interface:
  // a daughter D of A flush on a same-material contact A|B gets its
  // D↔B, a daughter E of D in a same-material mother M its E↔M.
  // Hidden interfaces are dropped at the end of Extract.
  // --------------------------------------------------------
  auto has_daughters = [&](const VolumeInstance &v) {
    return children_of.count(v.id) > 0;
  };
  // the boundary as it is, A inside: enough for hidden interfaces,
  // which are never written
  auto unoriented = [](const TopoDS_Shape &boundary, const VolumeInstance &A,
                       const VolumeInstance &B) {
    return OrientResult{boundary, &A, &B};
  };

  auto emit = [&](const VolumeInstance &A, const VolumeInstance &B,
                  const OrientResult &orient, bool A_det, bool B_det) {
    OpticalInterface iface;
    iface.id = (int)assembly.interfaces.size();
    iface.volumeA = (int)A.id;
    iface.volumeB = (int)B.id;
    iface.nameA = A.name;
    iface.nameB = B.name;
    iface.materialA = A.material;
    iface.materialB = B.material;
    iface.pv_inside = orient.inside->name;
    iface.pv_outside = orient.outside->name;
    iface.lv_inside = orient.inside->lv_name;
    iface.lv_outside = orient.outside->lv_name;
    iface.mat_inside = orient.inside->material;
    iface.mat_outside = orient.outside->material;
    iface.is_detector = A_det || B_det;
    if (A_det)
      iface.detector_channel = optical_detectors.at(A.name);
    else if (B_det)
      iface.detector_channel = optical_detectors.at(B.name);
    iface.boundary = orient.boundary;
    assembly.interfaces.push_back(iface);

    interfaces_of_volume[A.id].push_back(iface.id);
    interfaces_of_volume[B.id].push_back(iface.id);

    if (A.material == B.material)
      return; // hidden interface: not printed

    std::cout << "INTERFACE " << iface.id << ":\n  " << iface.pv_inside << " ("
              << iface.mat_inside << ")\n"
              << "  --> " << iface.pv_outside << " (" << iface.mat_outside
              << ")\n"
              << (iface.is_detector
                      ? "  detector channel: " +
                            std::to_string(iface.detector_channel) + "\n"
                      : "")
              << std::endl;
  };

  // --------------------------------------------------------
  // steal_for — a daughter D lying flush on the wall of its mother M
  // takes over the part of M's outward interfaces M↔X (X not a child
  // of M) under its footprint: that part becomes D↔X and is cut out
  // of M↔X. All M↔X exist already (groups are processed top-down);
  // flush grand-daughters in turn steal from D↔X.
  //
  // The cuts are collected per M↔X in `pending_steals` (one per
  // group) and applied after the group's daughters loop, one
  // SubtractPatches per interface: fewer Booleans, and every daughter
  // sees the same uncut boundary.
  //
  // Called under the lock: it reads and extends the shared containers.
  // --------------------------------------------------------
  auto steal_for =
      [&](const VolumeInstance &D, const VolumeInstance &M,
          const TopoDS_Shape &flush,
          std::unordered_map<int, std::vector<TopoDS_Shape>> &pending_steals) {
        auto it = interfaces_of_volume.find(M.id);
        if (it == interfaces_of_volume.end())
          return;

        std::vector<int> snapshot = it->second; // copy: emit() extends the map

        for (int idx : snapshot) {
          int vA = assembly.interfaces[idx].volumeA;
          int vB = assembly.interfaces[idx].volumeB;
          int x_id = (vA == (int)M.id) ? vB : vA;

          if (x_id == (int)D.id)
            continue; // skip the M↔D interface itself
          auto xit = id_to_index.find((uint64_t)x_id);
          if (xit == id_to_index.end())
            continue;
          const VolumeInstance &X = volumes[xit->second];

          // only outward-facing interfaces: X must not be a child of M
          if (X.mother_id == M.id)
            continue;

          // the part of M↔X under D's footprint
          TopoDS_Shape I_boundary = assembly.interfaces[idx].boundary;
          TopoDS_Shape stolen =
              FindSharedFaces(flush, I_boundary, fuzzy_mm, kAreaFloor);
          if (!HasRealSurface(stolen, kAreaFloor))
            continue;

          // queue the cut of M↔X
          pending_steals[idx].push_back(stolen);

          // emit D↔X (oriented as siblings); same material: hidden, and only
          // if a daughter of D or X could steal from it
          if (D.material == X.material) {
            if (has_daughters(D) || has_daughters(X))
              emit(D, X, unoriented(stolen, D, X), false, false);
            continue;
          }
          bool D_det = is_det(D);
          bool X_det = is_det(X);
          OrientResult o =
              OrientInterfaceClassifier(stolen, D, X, D_det, X_det);
          emit(D, X, o, D_det, X_det); // may realloc assembly.interfaces
        }
      };

  // contacts between siblings of the same material (for the summary)
  long n_same_material_contacts = 0;

  // --------------------------------------------------------
  // mother groups in BFS order from the root (kNoMother), so a flush
  // daughter finds the interfaces of the level above. The depths in
  // `ordered_mothers` are non-decreasing and contiguous, i.e. it
  // splits into levels.
  // --------------------------------------------------------

  std::vector<uint64_t> ordered_mothers;
  std::unordered_map<uint64_t, int> depth_of;
  {
    std::vector<uint64_t> q;
    if (children_of.count(VolumeInstance::kNoMother)) {
      q.push_back(VolumeInstance::kNoMother);
      depth_of[VolumeInstance::kNoMother] = 0;
    }

    for (size_t h = 0; h < q.size(); ++h) {
      uint64_t m = q[h];
      ordered_mothers.push_back(m);
      int d = depth_of[m];
      auto cit = children_of.find(m);
      if (cit == children_of.end())
        continue;
      for (size_t di : cit->second) {
        uint64_t cid = volumes[di].id;
        if (children_of.count(cid) && !depth_of.count(cid)) {
          depth_of[cid] = d + 1;
          q.push_back(cid);
        }
      }
    }
    // groups not reachable from the root (should not exist): one extra
    // last level
    int stray_depth =
        ordered_mothers.empty() ? 0 : depth_of[ordered_mothers.back()] + 1;
    for (const auto &g : children_of) {
      if (!depth_of.count(g.first)) {
        depth_of[g.first] = stray_depth;
        ordered_mothers.push_back(g.first);
      }
    }
  }

  // --------------------------------------------------------
  // Parallelization. Levels run one after the other (a group steals
  // from interfaces of the level above); the groups of one level run
  // in parallel, one group per thread, since many small groups offer
  // far more parallelism than the loops within one group.
  // --------------------------------------------------------

  for (size_t level_begin = 0; level_begin < ordered_mothers.size();) {
    size_t level_end = level_begin;
    int level_depth = depth_of[ordered_mothers[level_begin]];
    while (level_end < ordered_mothers.size() &&
           depth_of[ordered_mothers[level_end]] == level_depth)
      ++level_end;

#pragma omp parallel for schedule(dynamic)
    for (size_t group_pos = level_begin; group_pos < level_end; ++group_pos) {
      uint64_t mother_id = ordered_mothers[group_pos];
      const std::vector<size_t> &daughters =
          children_of.find(mother_id)->second;

      // cuts of steal_for, per group (see there)
      std::unordered_map<int, std::vector<TopoDS_Shape>> pending_steals;

      // ====================================================
      // (1) sibling ↔ sibling: shared coincident faces
      //
      // Candidates: all daughter pairs whose cached boxes overlap. The
      // all-pairs box test is cheap even for 10^4 daughters (< 1 s); a
      // spatial grid fails on groups that mix many small daughters with
      // a few huge ones. The pairs run in parallel (dynamic: only pairs in
      // contact run Booleans); only the shared containers are locked.
      // ====================================================

      std::vector<std::pair<size_t, size_t>> sibling_pairs;
      for (size_t a = 0; a < daughters.size(); ++a)
        for (size_t b = a + 1; b < daughters.size(); ++b)
          if (!cache[daughters[a]].box.IsOut(cache[daughters[b]].box))
            sibling_pairs.emplace_back(a, b);

#pragma omp parallel for schedule(dynamic)
      for (size_t p = 0; p < sibling_pairs.size(); ++p) {
        size_t a = sibling_pairs[p].first;
        size_t b = sibling_pairs[p].second;
        const VolumeInstance &A = volumes[daughters[a]];
        const VolumeInstance &B = volumes[daughters[b]];

        // same-material siblings have no optical interface, but their
        // contact must still be cut out of both mother↔daughter boundaries
        bool same_material = (A.material == B.material);

        TopoDS_Shape shared = FindSharedFacesCached(
            cache[daughters[a]].faces, cache[daughters[a]].faceBox,
            cache[daughters[b]].faces, cache[daughters[b]].faceBox, fuzzy_mm,
            kAreaFloor);

        if (!HasRealSurface(shared, kAreaFloor))
          continue;

          // to be cut out of both mother↔daughter boundaries
#pragma omp critical(iface_extract)
        {
          shared_per_daughter[A.id].push_back(shared);
          shared_per_daughter[B.id].push_back(shared);
        }

        if (same_material) {
#pragma omp atomic
          ++n_same_material_contacts;
          // hidden, only as a steal source for daughters of A or B
          if (has_daughters(A) || has_daughters(B)) {
#pragma omp critical(iface_extract)
            emit(A, B, unoriented(shared, A, B), false, false);
          }
          continue;
        }

        bool A_det = is_det(A);
        bool B_det = is_det(B);

        OrientResult orient =
            OrientInterfaceClassifier(shared, A, B, A_det, B_det);

#pragma omp critical(iface_extract)
        emit(A, B, orient, A_det, B_det);
      }

      // ====================================================
      // (2) mother ↔ daughter: containment (none for the top-level
      //     volumes: the World is not a volume here)
      // ====================================================

      if (mother_id == VolumeInstance::kNoMother)
        continue;

      auto mit = id_to_index.find(mother_id);
      if (mit == id_to_index.end())
        continue;
      const VolumeInstance &mother = volumes[mit->second];

      // tight box of the mother, for the containment check below
      Bnd_Box motherTightBox;
      BRepBndLib::AddOptimal(mother.shape, motherTightBox, Standard_False,
                             Standard_False);

      // daughters in parallel, like the sibling pairs
#pragma omp parallel for schedule(dynamic)
      for (size_t dpos = 0; dpos < daughters.size(); ++dpos) {
        size_t di = daughters[dpos];
        const VolumeInstance &daughter = volumes[di];

        if (cache[mit->second].box.IsOut(cache[di].box))
          continue;

        // A daughter of the mother's material gets only a hidden
        // containment interface, and only if it has daughters that could
        // steal from it. Where it lies flush on the mother's wall it still
        // takes over the mother's outward interfaces (steal_for): there it,
        // not the mother, borders what lies beyond the wall.
        const bool same_material = (mother.material == daughter.material);

        // parts of the daughter's surface lying on the mother's wall: there
        // the mother has zero thickness, so they border what lies beyond it
        TopoDS_Shape flush = FindSharedFacesCached(
            cache[mit->second].faces, cache[mit->second].faceBox,
            cache[di].faces, cache[di].faceBox, fuzzy_mm, kAreaFloor);
        bool has_flush = HasRealSurface(flush, kAreaFloor);

        if (has_flush) {
#pragma omp critical(iface_extract)
          steal_for(daughter, mother, flush, pending_steals);
        }

        if (same_material && !has_daughters(daughter))
          continue;

        // The containment interface starts from the daughter's whole
        // surface: Geant4 requires every daughter to lie inside its mother.
        // A daughter sticking out is a geometry error (check with Geant4's
        // overlap check); it is reported, not clipped. The box test only
        // catches gross cases.
        const TopoDS_Shape &result = daughter.shape;
        {
          Bnd_Box daughterTightBox;
          BRepBndLib::AddOptimal(daughter.shape, daughterTightBox,
                                 Standard_False, Standard_False);
          double mx0, my0, mz0, mx1, my1, mz1, dx0, dy0, dz0, dx1, dy1, dz1;
          motherTightBox.Get(mx0, my0, mz0, mx1, my1, mz1);
          daughterTightBox.Get(dx0, dy0, dz0, dx1, dy1, dz1);
          const double t = fuzzy_mm;
          if (dx0 < mx0 - t || dy0 < my0 - t || dz0 < mz0 - t ||
              dx1 > mx1 + t || dy1 > my1 + t || dz1 > mz1 + t) {
#pragma omp critical(iface_extract)
            std::cout << "  [WARN] daughter " << daughter.name
                      << " extends beyond the bounding box of its mother "
                      << mother.name << " (check Geant4 overlaps)\n";
          }
        }

        if (!HasRealSurface(result, kAreaFloor))
          continue;

        // cut out of M↔D: contacts with siblings and the flush part.
        // (Locked: this group's entries are complete, but other groups
        // may be inserting into the map.)
        std::vector<TopoDS_Shape> patches;
#pragma omp critical(iface_extract)
        {
          auto pit = shared_per_daughter.find(daughter.id);
          if (pit != shared_per_daughter.end())
            patches = pit->second;
        }
        if (has_flush)
          patches.push_back(flush);

        // the daughter's volume id labels the warnings (M↔D has no id yet)
        bool warned = false;
        TopoDS_Shape boundary = SubtractPatches(
            result, patches, fuzzy_mm, kAreaFloor, (int)daughter.id, warned);

        if (!HasRealSurface(boundary, kAreaFloor))
          continue; // whole surface shared away with siblings / flush

        if (same_material) {
#pragma omp critical(iface_extract)
          emit(daughter, mother, unoriented(boundary, daughter, mother), false,
               false);
          continue;
        }

        bool mother_det = is_det(mother);
        if (mother_det) {
#pragma omp critical(iface_extract)
          std::cout << "  [WARN] mother volume " << mother.name
                    << " is an optical detector but forced to lv_outside\n";
        }

        OrientResult orient = OrientInterfaceForced(boundary, daughter, mother);

        // daughter passed as A so the detector channel resolves to it
#pragma omp critical(iface_extract)
        emit(daughter, mother, orient, is_det(daughter), mother_det);
      }

      // apply the cuts of steal_for, one SubtractPatches per interface.
      // Only reading and writing the boundary are locked (another group
      // may be reallocating assembly.interfaces in emit()).
      for (auto &kv : pending_steals) {
        int idx = kv.first;
        TopoDS_Shape I_boundary;
#pragma omp critical(iface_extract)
        I_boundary = assembly.interfaces[idx].boundary;

        bool warned = false;
        TopoDS_Shape shrunk = SubtractPatches(I_boundary, kv.second, fuzzy_mm,
                                              kAreaFloor, idx, warned);

#pragma omp critical(iface_extract)
        {
          assembly.interfaces[idx].boundary = shrunk;
          if (!HasRealSurface(shrunk, kAreaFloor))
            std::cout << "  [INFO] interface " << idx
                      << " fully re-attributed to daughter(s) of mother_id="
                      << mother_id << "\n";
        }
      }
    }

    level_begin = level_end;
  } // end level-parallel loop

  // drop the hidden same-material interfaces
  long n_hidden = 0;
  {
    std::vector<OpticalInterface> visible;
    visible.reserve(assembly.interfaces.size());
    for (auto &iface : assembly.interfaces) {
      if (iface.materialA == iface.materialB) {
        ++n_hidden;
        continue;
      }
      visible.push_back(std::move(iface));
    }
    assembly.interfaces = std::move(visible);
  }

  // --------------------------------------------------------
  // deterministic order: the emission order depends on the thread
  // timing, the volume ids (from the serial traversal) do not
  // --------------------------------------------------------
  std::sort(assembly.interfaces.begin(), assembly.interfaces.end(),
            [](const OpticalInterface &x, const OpticalInterface &y) {
              auto key = [](const OpticalInterface &i) {
                return std::minmax(i.volumeA, i.volumeB);
              };
              return key(x) < key(y);
            });

  // --------------------------------------------------------
  // drop interfaces fully taken over by flush daughters (empty
  // boundary) and number the rest 0..N-1 in this order
  // --------------------------------------------------------

  {
    std::vector<OpticalInterface> kept;
    kept.reserve(assembly.interfaces.size());
    for (auto &iface : assembly.interfaces) {
      if (!HasRealSurface(iface.boundary, kAreaFloor)) {
        std::cout << "  [INFO] dropping interface " << iface.id << " ("
                  << iface.pv_inside << " -> " << iface.pv_outside
                  << "): fully re-attributed to a flush daughter\n";
        continue;
      }
      iface.id = (int)kept.size();
      kept.push_back(std::move(iface));
    }
    assembly.interfaces = std::move(kept);
  }

  std::cout << "\nTotal interfaces found: " << assembly.interfaces.size()
            << " (" << n_same_material_contacts
            << " contacts between siblings of the same material cut out, "
            << n_hidden << " hidden same-material interfaces dropped)"
            << std::endl;
  PrintBooleanAlerts();
}

// ============================================================
// WriteInterfacesJSON — after SurfaceMesher filled in the mesh data
// ============================================================

void InterfaceExtractor::WriteInterfacesJSON(const DetectorAssembly &assembly,
                                             const std::string &outDir) {
  json arr = json::array();

  for (const auto &iface : assembly.interfaces) {

    json det_id = nullptr;
    if (iface.is_detector)
      det_id = iface.detector_channel;

    json entry;
    entry["id"] = iface.id;
    entry["stl"] =
        iface.stl_override.empty()
            ? "cad/interfaces/interface_" + std::to_string(iface.id) + ".stl"
            : iface.stl_override;
    entry["pv_inside"] = iface.pv_inside;
    entry["pv_outside"] = iface.pv_outside;
    entry["lv_inside"] = iface.lv_inside;
    entry["lv_outside"] = iface.lv_outside;
    entry["material_inside"] = iface.mat_inside;
    entry["material_outside"] = iface.mat_outside;
    entry["surface"] = iface.is_detector ? "detector" : "default";
    entry["detector_id"] = det_id;
    entry["n_triangles"] = iface.n_triangles;
    entry["area_mm2"] = iface.area_mm2;
    entry["mesh_area_mm2"] = iface.mesh_area_mm2;
    entry["occ_area_mm2"] = iface.occ_area_mm2;
    entry["n_open_edges"] = iface.n_open_edges;
    entry["n_nonmanifold_edges"] = iface.n_nonmanifold_edges;
    entry["n_degenerate_tris"] = iface.n_degenerate_tris;
    entry["mesh_empty"] = iface.mesh_empty;

    arr.push_back(entry);
  }

  std::string path = outDir + "/metadata/interfaces.json";
  std::ofstream f(path);

  if (!f) {
    std::cerr << "ERROR: could not write " << path << std::endl;
    return;
  }

  f << std::setw(2) << arr << std::endl;
  std::cout << "Wrote " << path << std::endl;
}

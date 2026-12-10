// license:GPLv3+

#pragma once

#include <filesystem>
#include <functional>
#include <string>
#include <vector>

// Holes cut in a static mesh host's upward faces at load, in place, before the finder's tree (runs/2026-11-16-meshholes/paper.md sections 3, 4, 6).
// Each part that cuts one declares its closed outline during its setup (Add); Build cuts every outline into the static mesh host under it (the faces under the outline are
// replaced by faces around it plus a wall per rim edge), after every host exists and before ContactSurfaceHost::FinderBuild. The contact then reads the holes from the mesh
// itself (BarsTriangles, the shared static mesh path): no hole list at contact time. Pure SI (metres); the list is cleared when the physics engine is built.
namespace MeshHoles
{
   // A joined hole as Build cut it, for the drawing (parts/playfieldcutdraw.cpp: drawn hole = physics hole). World, VPX units (metres / ContactSystem::kMetresPerUnit).
   struct DrawnHole
   {
      std::string name;                    // the joined outlines' names (a + b)
      double unit = 1.0;                   // metres per VPX unit
      std::string hostKind, hostName;      // the static mesh host the physics cut
      std::vector<std::vector<double>> rim;   // the joined outline's boundary loops as Build cut them (x0 y0 x1 y1 ..., counter-clockwise; Pieces' points in order, the same doubles / unit)
      std::vector<std::vector<double>> drawRim;   // the rim loops as drawn (the same order): the round parts on their true curve (circles, corner radii, slot ends; chords within 0.02 mm
                                           // inside it), the rest as cut; a tangent polygon's drawn curve lies inside its rim by at most its vertex excess (hole_round_mm)
      std::vector<std::vector<char>> drawFloored;   // per drawRim point: the edge from it is floored (a floor meets the top there: no rim wall)
      double topZ = 0.0, thick = 0.0;      // the host's top at the hole and the walls' depth (VPX units)
      bool walls = false;                  // walls cut (the joined outline's inscribed circle at least the ball's radius)
      bool draw = true;                    // drawn (false: every joined outline says draw = 0)
      int physWallTris = 0;                // the wall triangles Build emitted (2 per wall quad, end faces included)
      bool onTop = true;                   // the rim lies on the host's top (false: an outline cut after the others into another's floor, a slot in the groove)
      // one round outline (Round) cut whole: a single outline, no floor, no chamfer, its one rim loop every corner of Round's tangent polygon of that circle; its declared centre and
      // radius (VPX units: the circle every edge touches) and N edges. Core piece 2e (coresurfaces.h) builds the exact ring and wall from these, replacing the polygon's faces
      bool round = false;
      double roundX = 0.0, roundY = 0.0, roundR = 0.0;
      int roundN = 0;
      // piece 5a (StaticSurfaceDesign 7.3 piece 5): a groove cut (one per hole, its first groove outline): the true circular cylinder its floor approximates (VPX units): radius grooveR
      // about the axis from (grooveX, grooveY) at grooveZc above the top at s = 0 (the square end), running along the unit plan direction (grooveDx, grooveDy) up the lane and rising by
      // grooveRise over grooveLen (the cut's own dMax per Lg). Core piece 5a (coresurfaces.h GrooveFeat) reads it in place of the floor faces
      bool groove = false;
      double grooveX = 0.0, grooveY = 0.0, grooveDx = 0.0, grooveDy = 0.0, grooveR = 0.0, grooveZc = 0.0, grooveLen = 0.0, grooveRise = 0.0;
      // surface bundle B (static_curves; runs/2026-12-08-surface-bundle/brief.md B): the round parts of the rim as the cut declared them, kept for the read (coresurfaces.h reads them
      // in place of their polygon). Metres (the declared sizes, not converted); only for a hole cut from one outline (a joined hole keeps its polygon), circle arcs of any radius (ring
      // contact, StaticSurfaceDesign 8 R1: a ball conforming to an arc smaller than it is read by the line law): kind 0 a circle or a rounded corner as a tangent polygon, centre (cx, cy), radius r, from angle a0 counter-clockwise by da (2 pi: whole), rPoly the polygon's vertex radius
      // kind 2 (brief_ring2 K, a chamfered circle): its cone, outer radius r at the top (rPoly its polygon's), inner radius ri at depth below the top
      struct RimCurve
      {
         int kind = 0;
         double cx = 0.0, cy = 0.0, r = 0.0, rPoly = 0.0, a0 = 0.0, da = 0.0, ri = 0.0, depth = 0.0;
      };
      std::vector<RimCurve> curves;
      // rim loop (brief_ring2 L1; StaticSurfaceDesign 8 R1): the rim of a cut whose shape is declared with straight sides (rectangle, triangle, slot) as ONE closed loop, counter-
      // clockwise around the hole (the hole on its left), metres: kind 0 a line (x0, y0) -> (x1, y1); 1 a circle arc: centre (cx, cy), radius r, from angle a0 by the signed sweep
      // da (+ counter-clockwise; a rounded corner, a slot's round end), rPoly its polygon's vertex radius; 2 a slot ramp's parabola piece u = L - w^2 / (2 U1) in the frame at the
      // end's centre (cx, cy), (lx, ly) along out of the end, (px, py) across, from w0 to w1 (chained into circle arcs at the read's build, coresurfaces.h ChainOfCurve's fit);
      // floored: its lower side the ramp's V floor (to the axis point at depth dF (L - u) / (L - ua)), else the wall below it (or open). Empty: no loop (a circle, a chamfer: their
      // circles; a joined hole: its polygon)
      struct LoopSeg
      {
         int kind = 0;
         double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0, cx = 0.0, cy = 0.0, r = 0.0, a0 = 0.0, da = 0.0, rPoly = 0.0;
         double lx = 0.0, ly = 0.0, px = 0.0, py = 0.0, U1 = 0.0, L = 0.0, w0 = 0.0, w1 = 0.0, dF = 0.0, ua = 0.0;
         bool floored = false;
      };
      std::vector<LoopSeg> loop;
      std::vector<float> wood;            // the wall, floor and side triangles Build emitted (before the T-junction pass), 3 vertices each of 6 floats: x y z (VPX units), along (VPX
                                           // units: the rim length on walls, x + y elsewhere), depth below the top (VPX units), kind: 0 a floor (wound to face up), 1 a rim wall (wound to
                                           // face into the hole), 2 a wall under a floor's open edge, 3 a side face (2 and 3: wound either way)
   };
   // a new load: the outline list and the drawn holes cleared; roundMm: [Features] hole_round_mm, Round's vertex excess (physicsini.h)
   void Clear(double roundMm);
   // [Features] mesh_overlap_repair = 1: in every static collidable mesh host (playfield, wall, ramp, primitive), the faces of one host that lie on one plane and overlap in it are made to
   // cover the surface once (a face wholly covered by smaller ones dropped, one partly covered clipped by them), then welded and linked again; log only. Before Build.
   void RepairOverlaps(bool on);
   // a part's hole keys (to-do N11): read from [Triggers] / [Trigger:<name>] (Button, Star), [Kicker:<name>] (type physical), [Turntable:<name>] and [PlayfieldCut:<name>]
   struct HoleKeys
   {
      bool cut = true;              // cut_hole = 1 | 0: 1 (default) the part's hole is cut in the mesh under it; 0 no hole (no Add: the part sits on the whole surface)
      bool draw = true;             // draw = 1 | 0: 1 (default) the hole is drawn as the physics cut it; 0 cut in the physics but not drawn (the drawn top stays whole there)
      double wallDepthMm = -1.0;    // wall_depth_mm: the hole's walls' depth below the top, mm (above 0); absent = the cut host's thickness_mm (contacthost.h). Joined holes: the deepest
      std::string host;             // host = <static mesh name> (playfield, wall or primitive; not a ramp): the part sits on that mesh's top at its x, y (HostTop) and its hole is cut and drawn
                                    // in that mesh; absent = the part's own height (a part's VPX Surface, a turntable's playfield_z or the playfield around it) and the nearest top at or below it
   };
   // true when lowerKey is one of HoleKeys' keys (its value read into h: v for the numbers, text, the value as written, for host); a bad wall_depth_mm (0 or less) is kept as absent, with a notice
   bool HoleKey(HoleKeys &h, const std::string &lowerKey, double v, const std::string &text, const std::string &where);
   // a static mesh host's top at x, y (VPX units), the one lookup of the host key ([PlayfieldCut:<name>] and every part): host named = that mesh's highest up face there; "" = the highest
   // playfield surface. zU: the top (VPX units); thickM: that host's thickness_mm (m)
   enum class Top { Found, Ramp, NoMesh, NoTop };   // NoMesh: no static mesh of that name; NoTop: none of its up faces under x, y
   Top HostTop(const std::string &host, double xU, double yU, double &zU, double &thickM);
   // a part's host key (Star, Button, physical kicker, turntable): true with zU = the named host's top at x, y; false with a notice and WARN (rule 8) saying what to fix (the part keeps its own height, its hole is not cut)
   bool PartOnHost(const std::string &part, const std::string &host, double xU, double yU, double &zU);
   // a placed part's height (Star, Button, physical kicker, wire switch; brief 2026-11-17 4), logged with the rule that set it: host named = that host's top at x, y (PartOnHost; refused: surfaceZ,
   // returns false, no hole); else its VPX Surface named = surfaceZ (GetSurfaceHeight of it); else the highest playfield-kind top at x, y (HostTop with no host, a [PlayfieldCut]'s lookup);
   // none there: surfaceZ with a notice. zU: the height (VPX units)
   bool PartHeight(const std::string &part, const std::string &host, const std::string &surface, double xU, double yU, double surfaceZ, double &zU);
   // the parts whose height comes from their host (Star, Button, physical kicker): PhysicSetup registers the height-dependent rest of its setup here, PlaceParts runs them once every host exists
   // (PhysicsEngine, after the item loop and the playfield host, before Turntables::Setup), in registration order (table item order), then empties the list (no part kept past the load); Clear empties it too
   void Defer(std::function<void()> place);
   void PlaceParts();
   // a closed outline x0 y0 x1 y1 ... (m); partZ: the part's height (m); the host is keys.host when named, else the nearest top below partZ. Walls down by the wall depth only where the ball can pass through
   // (the joined outline's largest inscribed circle at least the ball's radius, paper section 3 step 4)
   void Add(const std::string &name, const std::vector<double> &xy, double partZ, const HoleKeys &keys);
   // the table's [PlayfieldCut:<name>] sections (shapes slot, groove, rectangle, circle, triangle; keys in meshholes.cpp Parse) as outlines; file: the table's physics ini
   void AddIniCuts(const std::filesystem::path &file);
   // every joined hole Build cut on this load (the drawing's record; cleared with the outlines)
   const std::vector<DrawnHole> &Drawn();
   // a round outline of radius r (m) about x y with edges tangent to the circle: N = max(24, smallest N with r (1 / cos(pi / N) - 1) <= hole_round_mm, default 0.2 mm) (paper section 4)
   // n > 0: that many edges instead (a chamfer's inner ring takes its outer ring's N: one face pair per edge between them)
   std::vector<double> Round(double x, double y, double r, int n = 0);
   // the closed outline x0 y0 x1 y1 ... (m) grown by d (m): each edge moved d outward, parallel, each vertex where its two edges' moved lines cross
   std::vector<double> Offset(const std::vector<double> &xy, double d);
   void Build();
}

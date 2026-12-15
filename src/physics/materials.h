// license:GPLv3+
//
// The shared material table (MaterialDesign.md, step M1a; to-do 1.85). One row per material, each holding its values AS TODAY'S CODE USES THEM and their form, with the source
// comment of today's code. One conversion per field gives the law's input (RubberContact::RubberParams). M1b: every part names its row and takes its material values from it (no
// material numbers in part code); [Materials] of the physics ini overrides any row field (row.field); the old part keys (kOldKeys) are read as row overrides, warned.
// The dump VPX_MATERIAL_DUMP=<file> (TestingPlaybook 8) writes every part's law inputs.
// Rows hold their friction and damping against the steel ball (MaterialDesign 4), except the pair rows marked 'part on stop'. Geometry (thickness, edge radius, stop radii, the
// sideways-stiffness section factor) is not in the table (MaterialDesign 6). Pure SI, no VPX types.
#pragma once

#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <string>
#include <algorithm>
#include <set>
#include <vector>
#include "physics/rubbercontact.h"

namespace Materials
{
   // The form of a row's stiffness value (MaterialDesign 1, trace_mat (f)1). The law takes E* = eMpa / (1 - nu^2) of the surface alone (rubbercontact.h ImpactRestitutionKK: a rigid ball)
   enum class Stiff
   {
      E_Nu05,     // E taken at nu 0.5 (rubber, the playfield's 7875 = E* 10.5 GPa): law eMpa = value, nu = 0.5
      E_RealNu,   // E with the material's real nu (plastic 2500 / 0.35, hinge wire steel): law eMpa = value, nu = row nu
      EstarBall,  // a combined E* against the steel ball (or the stop's partner), passed with nu 0 (bumper ring, fork, stops): law eMpa = value, nu = 0
      PairHalfE   // the ball pair: the ball steel's E, the pair's law eMpa = value * 0.5 with the steel's nu (contactsystem.cpp rpBall)
   };
   // The form of a row's damping (MaterialDesign 2)
   enum class Damp
   {
      Alpha,       // Hunt-Crossley alpha, s/m, as is (rubber, bat rubber, playfield, turntable, ball pair)
      Restitution, // restitution e at the test speed vRef against the partner: the viscoelastic (Kuwabara-Kono) law's gamma from CalibrateKK
      Constant     // restitution e the same at every speed (part-on-stop rows: the bumper ring's stops, the rollover cap's stops), as is
   };

   struct Row
   {
      const char *name;       // the ini row name ([Materials] name.field)
      double stiff;           // stiffness value as reported, MPa, in the form `sform`
      Stiff sform;
      double nu;              // the material's Poisson ratio (read by E_RealNu and PairHalfE only)
      Damp dform;
      double alpha;           // Damp::Alpha: s/m
      double e, vRef;         // Damp::Restitution: restitution at vRef m/s against the partner
      double tanDelta;        // loss tangent (rolling resistance, normalLoss, a rubber's shearTan)
      double mu;              // static friction against the partner
      double rolling;         // rolling-resistance floor (RubberParams rollingMu; the ball pair: ball_rolling_resistance)
      const char *partner;    // what the damping and friction are measured against
      const char *source;     // the source comment of today's code
   };

   constexpr double kSteelEstarMpa = 200e9 / (2.0 * (1.0 - 0.3 * 0.3)) * 1e-6;   // steel on steel E* (the steel rows below; groupstep.h AssumedStopK reads it as stop_steel's EstarPa): literature constant

   enum RowId { SteelBall, RingSteel, ForkSteel, WireSteel, StopSteel, SpringStopSteel, CoilStopSteel, RingStopRubber, CapStopPlastic, BatRubber, RingRubber, SkirtPlastic, BodyPlastic,
                LacqueredWood, WoodEdge, Glass, Nylon, Turntable, HardSurface, CapPlastic, KickerCup, SwitchWire, GateWire, SpinnerWire, PivotSteel, SpinnerPivot,
                PlungerBore, kRows };

   // Defaults = the values the parts held in their code before the table (M1b); the per-object stock VPX values still apply on top (MaterialDesign 7: dropped in M2)
   inline Row g_rows[kRows] = {
      // ball pair: contactsettings.h:23-28 ball_e_mpa / ball_nu / ball_alpha / ball_tan_delta / ball_mu / ball_rolling_resistance [Contact]: literature (E, nu), none (alpha, mu)
      { "steel_ball", 200000.0, Stiff::PairHalfE, 0.3, Damp::Alpha, 0.05, 0.0, 0.0, 0.0, 0.15, 0.003, "steel ball", "contactsettings.h:23-28: literature E / nu; alpha, mu none stated" },
      // bumper ring: contactbumper.h:64 / 231: E* of steel on steel with nu 0; restitution 0.85 at 0.5 m/s (literature, PartData 3); mu 0.35 guess. CONFLICT with fork_steel (e 0.6)
      { "ring_steel", kSteelEstarMpa, Stiff::EstarBall, 0.0, Damp::Restitution, 0.0, 0.85, 0.5, 0.0, 0.35, 0.0, "steel ball", "contactbumper.h:64,231: E* literature; e 0.85 PartData 3; mu guess" },
      // autoplunger fork tines: autoplunger.h:46-49 / 100-104: 'as the bumper ring' but e 0.6 at 0.5 m/s, ESTIMATED. CONFLICT with ring_steel
      { "fork_steel", kSteelEstarMpa, Stiff::EstarBall, 0.0, Damp::Restitution, 0.0, 0.6, 0.5, 0.0, 0.35, 0.0, "steel ball", "autoplunger.h:46-49,100: ESTIMATED as the bumper ring (ring now 0.85)" },
      // hinge wires (gate, spinner, wire switch): hingegroup.h:741-746: E = kSteelEstar (1 - 0.09) with nu 0.3 (the same E* in another form), tan delta 0; e and mu per object
      // (stock gate / spinner material, wire switch 0.3 / 0.02 wireswitchgroup.h:48) at 1 m/s
      { "wire_steel", kSteelEstarMpa * (1.0 - 0.3 * 0.3), Stiff::E_RealNu, 0.3, Damp::Restitution, 0.0, 0.3, 1.0, 0.0, 0.3, 0.0, "steel ball", "hingegroup.h:741-746: literature; e / mu per object" },
      // part on stop (not a ball contact): steel stops of gate / spinner / plunger / autoplunger bodies (bodypart.h:75-80, groupstep.h:1218): E* with nu 0, e 0.5 at 0.1 m/s (gategroup.h:43)
      { "stop_steel", kSteelEstarMpa, Stiff::EstarBall, 0.0, Damp::Restitution, 0.0, 0.5, 0.1, 0.0, 0.0, 0.0, "steel stop (part on stop)", "bodypart.h:75-80: E* literature; stop_e none stated" },
      // part on stop: the wire switch's spring-steel stops (wireswitchgroup.h:44, 94): E* of steel, e 0.2 at 0.1 m/s, ESTIMATE. CONFLICT with stop_steel (e 0.5)
      { "spring_stop_steel", kSteelEstarMpa, Stiff::EstarBall, 0.0, Damp::Restitution, 0.0, 0.2, 0.1, 0.0, 0.0, 0.0, "steel stop (part on stop)", "wireswitchgroup.h:44: ESTIMATE" },
      // part on stop: the bumper ring's coil stop, steel on steel (contactbumper.h:54, 242; bumpergroup.h:597): E*, e 0.3 at every speed, guess. CONFLICT with stop_steel (0.5 at 0.1 m/s)
      { "coil_stop_steel", kSteelEstarMpa, Stiff::EstarBall, 0.0, Damp::Constant, 0.0, 0.3, 0.0, 0.0, 0.0, 0.0, "bumper ring (part on stop)", "contactbumper.h:54: guess" },
      // part on stop: the bumper ring's rest stop rubber (contactbumper.h:54, 243): E 30 MPa at nu 0.5, e 0.4 at every speed, guess
      { "ring_stop_rubber", 30.0, Stiff::E_Nu05, 0.5, Damp::Constant, 0.0, 0.4, 0.0, 0.0, 0.0, 0.0, "bumper ring (part on stop)", "contactbumper.h:54: guess" },
      // part on stop: the rollover cap's stops, plastic on plastic (buttoncap.h:41, 193-202): the skirt's E 2500 / nu 0.35 as a pair (E* = E / (2 (1 - nu^2))), e 0.2 at every speed, ESTIMATED from video
      { "cap_stop_plastic", 2500.0, Stiff::PairHalfE, 0.35, Damp::Constant, 0.0, 0.2, 0.0, 0.0, 0.0, 0.0, "plastic cap (part on stop)", "buttoncap.h:41: ESTIMATED from the user's video" },
      // flipper bat rubber: coilmodel.h:39-46 rubber_* [Flippers]: E 12 at nu 0.5 none stated (PartData 6: white 2 / black 4), alpha 0.05 none stated, mu 0.8 user 2026-10-30,
      // tan delta 0.05 PROVISIONAL. CONFLICT with ring_rubber (alpha 0.18 vs 0.05)
      { "bat_rubber", 12.0, Stiff::E_Nu05, 0.5, Damp::Alpha, 0.05, 0.0, 0.0, 0.05, 0.8, 0.0, "steel ball", "coilmodel.h:39-46: E none stated; mu user 2026-10-30; tan PROVISIONAL" },
      // rings, bands, wall / primitive rubbers, plunger tip: contacthost.h:28-43 [Rubbers]: E 12 at nu 0.5 none stated, alpha 0.18 fits user rebound targets, mu 0.8 user 2026-10-30,
      // tan delta 0.05 none. The plunger tip copies these by hand (plungerrod.h:75-76)
      { "ring_rubber", 12.0, Stiff::E_Nu05, 0.5, Damp::Alpha, 0.18, 0.0, 0.0, 0.05, 0.8, 0.0, "steel ball", "contacthost.h:28-43: alpha fits user rebound targets; mu user 2026-10-30" },
      // bumper skirt, rollover cap: contactbumper.h:63 (JetBumper::Params): polycarbonate E 2500 nu 0.35 guess, e 0.9 at 0.5 m/s literature PartData 3, mu 0.3 guess, tan delta 0.
      // CONFLICT with body_plastic (7875)
      { "skirt_plastic", 2500.0, Stiff::E_RealNu, 0.35, Damp::Restitution, 0.0, 0.9, 0.5, 0.0, 0.3, 0.0, "steel ball", "contactbumper.h:63: E guess; e PartData 3; mu guess" },
      // bumper base and cap meshes: bumper.cpp:246,275-277: the hard-surface default E 7875 at nu 0.5, e 0.5 at 1 m/s, mu 0.3 (none stated). CONFLICT with skirt_plastic
      { "body_plastic", 7875.0, Stiff::E_Nu05, 0.5, Damp::Restitution, 0.0, 0.5, 1.0, 0.05, 0.3, 0.003, "steel ball", "bumper.cpp:275-277: none stated" },
      // playfield (wood + lacquer) and the hard-surface default: contacthost.cpp:278-285 / 324-331: E 7875 at nu 0.5 (E* 10.5 GPa) UNVERIFIED published figures, alpha 0.5 (drop
      // tests e 0.55-0.65, published), tan delta 0.05 UNVERIFIED, mu the table's friction, rolling [Contact] rolling_resistance 0.003 (steel on wood 0.002-0.005)
      { "lacquered_wood", 7875.0, Stiff::E_Nu05, 0.5, Damp::Alpha, 0.5, 0.0, 1.0, 0.05, 0.3, 0.003, "steel ball", "contacthost.cpp:324-331: UNVERIFIED published figures" },
      // table edge: PhysicsEngine.cpp:442-444 [TableEdge]: E* about 1 GPa ESTIMATED (plywood across its plies), e 0.5 at 1 m/s ASSUMED, mu 0.4 ESTIMATED (handbook)
      { "wood_edge", 1000.0, Stiff::E_Nu05, 0.5, Damp::Restitution, 0.0, 0.5, 1.0, 0.05, 0.4, 0.003, "steel ball", "PhysicsEngine.cpp:442-444: ESTIMATED / ASSUMED" },
      // top glass: PhysicsEngine.cpp:449-451 [Glass]: E* 55 GPa handbook, e 0.85 at 1 m/s ASSUMED, mu 0.5 ESTIMATED
      { "glass", 55000.0, Stiff::E_Nu05, 0.5, Damp::Restitution, 0.0, 0.85, 1.0, 0.05, 0.5, 0.003, "steel ball", "PhysicsEngine.cpp:449-451: handbook E*; e ASSUMED" },
      // magnet coil body: PhysicsEngine.cpp:476-479 [Magnet:<name>]: nylon E* 2900 ESTIMATED, e 0.5 at 1 m/s ASSUMED, mu 0.3 ESTIMATED, tan delta 0.03 ESTIMATED
      { "nylon", 2900.0, Stiff::E_Nu05, 0.5, Damp::Restitution, 0.0, 0.5, 1.0, 0.03, 0.3, 0.003, "steel ball", "PhysicsEngine.cpp:476-479: ESTIMATED / ASSUMED" },
      // turntable disc: contacthost.cpp:343-349 (the playfield's block), turntable.cpp:51-52 mu 0.6 / rolling 0.03 [Turntable]: none stated
      { "turntable", 7875.0, Stiff::E_Nu05, 0.5, Damp::Alpha, 0.5, 0.0, 1.0, 0.05, 0.6, 0.03, "steel ball", "contacthost.cpp:343-349, turntable.cpp:51-52: none stated" },
      // the hard-surface default (walls, primitives, kicker cup, trigger host): today's copy of the playfield values (contacthost.h LoadHardSurfaceSettings / SetHardSurface defaults,
      // contacthost.cpp:287): E 7875 at nu 0.5, tan delta 0.05, rolling [Contact] rolling_resistance; restitution and friction per object (stock wall / part values). [Playfield] keys
      // do not reach it; [Surfaces] stays its kind-wide override (contacthost.cpp ApplySection). The damping and mu fields are not read (per object)
      { "hard_surface", 7875.0, Stiff::E_Nu05, 0.5, Damp::Alpha, 0.5, 0.0, 1.0, 0.05, 0.3, 0.003, "steel ball", "contacthost.cpp:278-287: the playfield's UNVERIFIED published figures" },
      // rollover cap and trigger host plastic: the bumper's built-in plastic defaults (buttoncap.h, trigger.cpp: JetBumper::Params default-built, no [Bumpers] keys, as before the
      // table): polycarbonate E 2500 nu 0.35 guess, e 0.9 at 0.5 m/s literature PartData 3, mu 0.3 guess, tan delta 0
      { "cap_plastic", 2500.0, Stiff::E_RealNu, 0.35, Damp::Restitution, 0.0, 0.9, 0.5, 0.0, 0.3, 0.0, "steel ball", "contactbumper.h:63 defaults: E guess; e PartData 3; mu guess" },
      // kicker cup: kicker.cpp:193-194 the stock wall defaults elasticity 0.3, friction 0.3 (a kicker has no physics material; NOT measured); stiffness: hard_surface's
      { "kicker_cup", 7875.0, Stiff::E_Nu05, 0.5, Damp::Restitution, 0.0, 0.3, 1.0, 0.05, 0.3, 0.003, "steel ball", "kicker.cpp:193-194: stock wall defaults, NOT measured" },
      // wire switch wire: wireswitchgroup.h:48 elasticity 0.3 at 1 m/s, friction 0.02 (none stated); stiffness and tan delta: wire_steel's (hingegroup.h SetContactLaw)
      { "switch_wire", kSteelEstarMpa * (1.0 - 0.3 * 0.3), Stiff::E_RealNu, 0.3, Damp::Restitution, 0.0, 0.3, 1.0, 0.0, 0.02, 0.0, "steel ball", "wireswitchgroup.h:48: none stated" },
      // gate wire: gategroup.h:51 defaults elasticity 0.3 at 1 m/s, friction 0.02; the stock per-object gate material still overrides them (MaterialDesign 7); stiffness: wire_steel's
      { "gate_wire", kSteelEstarMpa * (1.0 - 0.3 * 0.3), Stiff::E_RealNu, 0.3, Damp::Restitution, 0.0, 0.3, 1.0, 0.0, 0.02, 0.0, "steel ball", "gategroup.h:51: none stated" },
      // spinner wire: spinnergroup.h:53 defaults elasticity 0.3 at 1 m/s, friction 0.02; the stock per-object spinner material still overrides them; stiffness: wire_steel's
      { "spinner_wire", kSteelEstarMpa * (1.0 - 0.3 * 0.3), Stiff::E_RealNu, 0.3, Damp::Restitution, 0.0, 0.3, 1.0, 0.0, 0.02, 0.0, "steel ball", "spinnergroup.h:53: none stated" },
      // part on part (MaterialDesign 4 pair rows; only mu is read, the stiffness and damping fields are unset: no contact law): the pin wire in its bracket hole, steel on steel,
      // mu 0.3 (gategroup.h, wireswitchgroup.h muPivot; spinnergroup.h muPivotSpring): none stated. [Gate:] / [Switch:] / [Spinner:] mu_pivot still override it per kind / object
      { "pivot_steel", 0.0, Stiff::EstarBall, 0.0, Damp::Constant, 0.0, 0.0, 0.0, 0.0, 0.3, 0.0, "steel bracket hole (part on part)", "gategroup.h:44, wireswitchgroup.h:45, spinnergroup.h:37: none stated" },
      // part on part: the spinner's pin wire in its hole, mu 0.1 TUNED FOR FEEL (spinnergroup.h:36; user 2026-10-15: 0.3 spun 1/2 - 3/4 as much as a real spinner), not measured
      { "spinner_pivot", 0.0, Stiff::EstarBall, 0.0, Damp::Constant, 0.0, 0.0, 0.0, 0.0, 0.1, 0.0, "spinner bracket hole (part on part)", "spinnergroup.h:36: by feel, user 2026-10-15" },
      // part on part: the plunger rod in its bore, Coulomb on the side load, mu 0.2 ESTIMATED (plungerrod.h:68); [Plungers] bore_mu still overrides it
      { "plunger_bore", 0.0, Stiff::EstarBall, 0.0, Damp::Constant, 0.0, 0.0, 0.0, 0.0, 0.2, 0.0, "plunger sleeve bore (part on part)", "plungerrod.h:68: ESTIMATED" },
   };

   inline int Find(const std::string &name)
   {
      for (int i = 0; i < kRows; i++)
         if (name == g_rows[i].name)
            return i;
      return -1;
   }

   // [Materials] key row.field = value. False = unknown row or field (the caller warns). Fields: e_mpa (the stiffness value in its form), stiffness_form (e_nu05, e_nu, estar_ball,
   // ball_pair_half), nu, damping_form (alpha, restitution), alpha_s_per_m, restitution, restitution_ref_speed_ms, tan_delta, mu, rolling_resistance
   // A row field's range: the clamp of the old part key that feeds it (kOldKeys, today's loaders' clamp), applied once here for that key and for [Materials] row.field alike.
   // False = no clamp (no old key feeds the field)
   inline bool ClampRange(const std::string &rowField, double &lo, double &hi);
   enum class KeyResult { Ok, Unknown, NotNumber };
   // note: set when the value was clamped ("<was> is out of range, using <now>"); a value that is not a number (or NaN) keeps the field as it was (the caller warns)
   inline KeyResult ApplyKey(const std::string &key, const std::string &v, std::string *const note = nullptr)
   {
      const size_t dot = key.find('.');
      if (dot == std::string::npos)
         return KeyResult::Unknown;
      const int i = Find(key.substr(0, dot));
      if (i < 0)
         return KeyResult::Unknown;
      Row &r = g_rows[i];
      const std::string f = key.substr(dot + 1);
      double *const field = f == "e_mpa" ? &r.stiff : f == "nu" ? &r.nu : f == "alpha_s_per_m" ? &r.alpha : f == "restitution" ? &r.e : f == "restitution_ref_speed_ms" ? &r.vRef
                          : f == "tan_delta" ? &r.tanDelta : f == "mu" ? &r.mu : f == "rolling_resistance" ? &r.rolling : nullptr;
      if (field != nullptr)
      {
         char *end = nullptr;
         double x = strtod(v.c_str(), &end);
         if (end == v.c_str() || std::isnan(x))
            return KeyResult::NotNumber;
         double lo, hi;
         if (ClampRange(key, lo, hi))
         {
            const double c = std::min(std::max(x, lo), hi);
            if (c != x && note != nullptr)
               *note = std::to_string(x) + " is out of range [" + std::to_string(lo) + ", " + std::to_string(hi) + "], using " + std::to_string(c);
            x = c;
         }
         *field = x;
      }
      else if (f == "stiffness_form")
      {
         if (v == "e_nu05") r.sform = Stiff::E_Nu05;
         else if (v == "e_nu") r.sform = Stiff::E_RealNu;
         else if (v == "estar_ball") r.sform = Stiff::EstarBall;
         else if (v == "ball_pair_half") r.sform = Stiff::PairHalfE;
         else return KeyResult::Unknown;
      }
      else if (f == "damping_form")
      {
         if (v == "alpha") r.dform = Damp::Alpha;
         else if (v == "restitution") r.dform = Damp::Restitution;
         else if (v == "constant") r.dform = Damp::Constant;
         else return KeyResult::Unknown;
      }
      else
         return KeyResult::Unknown;
      return KeyResult::Ok;
   }

   // A reload of [Materials] starts from the defaults above (a key removed from the file takes its default again)
   inline void Reset()
   {
      static const std::vector<Row> defaults(g_rows, g_rows + kRows);   // (first call: before any key is applied)
      std::copy(defaults.begin(), defaults.end(), g_rows);
   }

   // The physics ini keys that set a material value before the table existed (M1b): each is read as an override of the row field(s) it feeds, with a WARN and one on-screen notice
   // per table start naming '[Materials] row.field' to use instead. Only the plain sections are listed: a per-object section ([<Kind>:<name>]) keeps its keys as per-object
   // overrides of that object (MaterialDesign 3). A key that fed several rows with one value feeds them all (targets separated by ','). lo, hi: the key's clamp in today's loader
   // (contactbatini.cpp ClampRubberSettings, contacthost.cpp Clamp: [Rubbers] e_mpa up to 1000 MPa, [Playfield] up to 1e6; contactsettings.cpp [Contact]); the [Bumpers] loader
   // clamps none of its material keys (lo > hi: no clamp)
   struct OldKey { const char *section, *key, *targets; double lo, hi; };
   inline constexpr double kNoClamp = 1.0, kNoClampHi = -1.0;
   inline constexpr OldKey kOldKeys[] = {
      { "flippers", "rubber_e_mpa", "bat_rubber.e_mpa", 0.1, 1000.0 },
      { "flippers", "rubber_alpha_s_per_m", "bat_rubber.alpha_s_per_m", 0.0, 2.0 },
      { "flippers", "rubber_mu", "bat_rubber.mu", 0.0, 3.0 },
      { "flippers", "rubber_tan_delta", "bat_rubber.tan_delta", 0.0, 2.0 },
      { "rubbers", "e_mpa", "ring_rubber.e_mpa", 0.1, 1000.0 },
      { "rubbers", "alpha_s_per_m", "ring_rubber.alpha_s_per_m", 0.0, 2.0 },
      { "rubbers", "mu", "ring_rubber.mu", 0.0, 3.0 },
      { "rubbers", "tan_delta", "ring_rubber.tan_delta", 0.0, 2.0 },
      { "playfield", "e_mpa", "lacquered_wood.e_mpa", 0.1, 1.0e6 },
      { "playfield", "alpha_s_per_m", "lacquered_wood.alpha_s_per_m", 0.0, 2.0 },
      { "playfield", "tan_delta", "lacquered_wood.tan_delta", 0.0, 2.0 },
      { "contact", "rolling_resistance", "lacquered_wood.rolling_resistance,hard_surface.rolling_resistance", 0.0, 0.1 },
      { "contact", "ball_e_mpa", "steel_ball.e_mpa", 1000.0, 1.0e6 },
      { "contact", "ball_nu", "steel_ball.nu", 0.0, 0.49 },
      { "contact", "ball_alpha", "steel_ball.alpha_s_per_m", 0.0, 1.0 },
      { "contact", "ball_tan_delta", "steel_ball.tan_delta", 0.0, 0.5 },
      { "contact", "ball_mu", "steel_ball.mu", 0.0, 1.5 },
      { "contact", "ball_rolling_resistance", "steel_ball.rolling_resistance", 0.0, 0.1 },
      { "bumpers", "plastic_e_mpa", "skirt_plastic.e_mpa", kNoClamp, kNoClampHi },
      { "bumpers", "plastic_restitution", "skirt_plastic.restitution", kNoClamp, kNoClampHi },
      { "bumpers", "plastic_mu", "skirt_plastic.mu", kNoClamp, kNoClampHi },
      { "bumpers", "steel_restitution", "ring_steel.restitution", kNoClamp, kNoClampHi },
      { "bumpers", "steel_mu", "ring_steel.mu", kNoClamp, kNoClampHi },
      { "bumpers", "ring_rest_stop_e", "ring_stop_rubber.restitution", kNoClamp, kNoClampHi },
      { "bumpers", "ring_coil_stop_e", "coil_stop_steel.restitution", kNoClamp, kNoClampHi },
      { "bumpers", "ring_rest_stop_e_mpa", "ring_stop_rubber.e_mpa", kNoClamp, kNoClampHi },
   };
   inline bool ClampRange(const std::string &rowField, double &lo, double &hi)
   {
      for (const OldKey &o : kOldKeys)
      {
         const std::string t = o.targets;
         for (size_t a = 0; a < t.size();)
         {
            const size_t b = std::min(t.find(',', a), t.size());
            if (t.compare(a, b - a, rowField) == 0)
            {
               lo = o.lo;
               hi = o.hi;
               return lo <= hi;
            }
            a = b + 1;
         }
      }
      return false;
   }
   // section, key: lower case. The part loaders skip these keys in these sections (the row has them)
   inline const OldKey *FindOldKey(const std::string &section, const std::string &key)
   {
      for (const OldKey &o : kOldKeys)
         if (section == o.section && key == o.key)
            return &o;
      return nullptr;
   }
   inline bool IsRowKey(const std::string &section, const std::string &key) { return FindOldKey(section, key) != nullptr; }
   // Applies an old key to every row it feeds (its clamp at the row, ApplyKey); returns its targets ("" = not an old key). result: NotNumber if the value is not a number (every
   // row keeps its value), note: the clamp's message if clamped
   inline std::string ApplyOldKey(const std::string &section, const std::string &key, const std::string &v, KeyResult &result, std::string &note)
   {
      result = KeyResult::Ok;
      const OldKey *const o = FindOldKey(section, key);
      if (o == nullptr)
         return std::string();
      const std::string t = o->targets;
      for (size_t a = 0; a < t.size();)
      {
         const size_t b = std::min(t.find(',', a), t.size());
         const KeyResult r = ApplyKey(t.substr(a, b - a), v, &note);
         if (r != KeyResult::Ok)
            result = r;
         a = b + 1;
      }
      return t;
   }

   // The conversion: a row's (value, form) -> the law's eMpa and nu as the parts set them today
   inline void LawStiffness(const Row &r, double &eMpa, double &nu)
   {
      switch (r.sform)
      {
      case Stiff::E_Nu05: eMpa = r.stiff; nu = 0.5; break;
      case Stiff::E_RealNu: eMpa = r.stiff; nu = r.nu; break;
      case Stiff::EstarBall: eMpa = r.stiff; nu = 0.0; break;
      case Stiff::PairHalfE: eMpa = r.stiff * 0.5; nu = r.nu; break;
      }
   }
   inline double LawEMpa(const int row) { double e, nu; LawStiffness(g_rows[row], e, nu); return e; }   // a part's RubberParams eMpa from its row
   inline double LawNu(const int row) { double e, nu; LawStiffness(g_rows[row], e, nu); return nu; }
   inline const Row &Get(const int row) { return g_rows[row]; }
   // A row's E* in Pa as its law takes it (eMpa 1e6 / (1 - nu^2)), computed once out of line: a caller's Hertz k = 4/3 E* sqrt(reff) then keeps the evaluation order of the code
   // before the table (a literal E* folded with 4/3; /fp:fast reorders an inline E* expression by 1 ulp, trap 112)
   // The ball_pair_half form keeps its own order, E 1e6 / (2 (1 - nu^2)) (buttoncap.h's cap stop before the table: halving E first differs by 1 ulp)
   __declspec(noinline) inline double EstarPa(const int row)
   {
      const Row &r = g_rows[row];
      if (r.sform == Stiff::PairHalfE)
         return r.stiff * 1e6 / (2.0 * (1.0 - r.nu * r.nu));
      double e, nu;
      LawStiffness(r, e, nu);
      return e * 1e6 / (1.0 - nu * nu);
   }

   // ---- the law-input dump (VPX_MATERIAL_DUMP=<file>; diagnostic only, read once; TestingPlaybook 8) ----
   // Every contact's law inputs as the parts built them, one line each (kind, object, contact role, field, %.17g), written sorted at the first cycle with a ball. Lines that are
   // the same in every column are written once (parts of one kind without an object name)
   inline const std::string &DumpPath()
   {
      static const std::string p = []() { const char *const e = getenv("VPX_MATERIAL_DUMP"); return std::string(e != nullptr ? e : ""); }();
      return p;
   }
   inline bool DumpOn() { return !DumpPath().empty(); }
   inline std::set<std::string> g_dump;
   inline bool g_dumped = false;
   inline void DumpValue(const char *kind, const char *name, const char *role, const char *field, const double v)
   {
      if (!DumpOn() || g_dumped)
         return;
      char b[512];
      snprintf(b, sizeof b, "%s\t%s\t%s\t%s\t%.17g", kind, name, role, field, v);
      g_dump.insert(b);
   }
   inline void Dump(const char *kind, const char *name, const char *role, const RubberContact::RubberParams &rp)
   {
      if (!DumpOn() || g_dumped)
         return;
      DumpValue(kind, name, role, "eMpa", rp.eMpa);
      DumpValue(kind, name, role, "nu", rp.nu);
      DumpValue(kind, name, role, "thicknessMm", rp.thicknessMm);
      DumpValue(kind, name, role, "alphaSPerM", rp.alphaSPerM);
      DumpValue(kind, name, role, "gammaKK", rp.gammaKK);
      DumpValue(kind, name, role, "betaLayer", rp.betaLayer);
      DumpValue(kind, name, role, "mu", rp.mu);
      DumpValue(kind, name, role, "shearScale", rp.shearScale);
      DumpValue(kind, name, role, "shearTan", rp.shearTan);
      DumpValue(kind, name, role, "twist", rp.twist ? 1.0 : 0.0);
      DumpValue(kind, name, role, "tanDelta", rp.tanDelta);
      DumpValue(kind, name, role, "rollingMu", rp.rollingMu);
      DumpValue(kind, name, role, "normalLoss", rp.normalLoss ? 1.0 : 0.0);
      DumpValue(kind, name, role, "zLoMm", rp.zLoMm);
      DumpValue(kind, name, role, "heightMm", rp.heightMm);
   }
   inline void DumpWrite()
   {
      if (!DumpOn() || g_dumped)
         return;
      g_dumped = true;
      FILE *const f = fopen(DumpPath().c_str(), "w");
      if (f == nullptr)
         return;
      for (const std::string &l : g_dump)
         fprintf(f, "%s\n", l.c_str());
      fclose(f);
      g_dump.clear();
   }
}

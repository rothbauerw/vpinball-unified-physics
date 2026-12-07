// license:GPLv3+
//
// Settings of the rebuilt gates and spinners (docs/unified-physics/GateSpinnerDesign.txt section 10) from the unified vpx_physics.ini: [Gates] / [Spinners] for all, then
// [Gate:<name>] / [Spinner:<name>] for one part. Values not stated by the user are UNVERIFIED defaults (see the design document and NewPhysicsReference).

#pragma once

#include <filesystem>
#include <fstream>
#include <string>

#include "physics/physicsini.h"
#include "physics/contactgate.h"
#include "physics/contactspinner.h"
#include "physics/contactbumper.h"
#include "physics/wireswitchgroup.h"
#include "physics/buttoncap.h"
#include "physics/standupface.h"
#include "physics/contacthost.h"

namespace PartsIni
{
   // Calls f(key, value, lowerValue) for every key of the sections `plain` (e.g. "gates") and then `kind:name` (e.g. "gate:gate1"), in file order within each pass
   template <class F> inline void ReadSections(const std::filesystem::path &file, const std::string &plain, const std::string &kindName, F f)
   {
      for (int pass = 0; pass < 2; pass++)
      {
         std::ifstream in(file);
         std::string line;
         bool on = false;
         const std::string want = PhysicsIni::Lower(pass == 0 ? plain : kindName);
         while (std::getline(in, line))
         {
            const size_t cmt = line.find_first_of("#;");
            if (cmt != std::string::npos)
               line.resize(cmt);
            line = PhysicsIni::Trim(line);
            if (line.empty())
               continue;
            if (line.front() == '[' && line.back() == ']')
            {
               on = PhysicsIni::Lower(PhysicsIni::Trim(line.substr(1, line.size() - 2))) == want;
               continue;
            }
            const size_t eq = line.find('=');
            if (!on || eq == std::string::npos)
               continue;
            const std::string key = PhysicsIni::Lower(PhysicsIni::Trim(line.substr(0, eq)));
            const std::string val = PhysicsIni::Trim(line.substr(eq + 1));
            f(key, atof(val.c_str()), PhysicsIni::Lower(val));
         }
      }
   }

   // Gate settings over `s` (the part's own values already filled in). Unknown keys are ignored.
   inline void LoadGate(GateModel::Settings &s, const std::filesystem::path &file, const std::string &name)
   {
      ReadSections(file, "gates", "gate:" + name, [&](const std::string &k, double v, const std::string &lv) {
         if (k == "pivot_height_mm") s.pivotHeightMm = v;
         else if (k == "hit_offset_mm") s.hitOffsetMm = v;
         else if (k == "depth_mm") s.depthMm = v;
         else if (k == "wire_d_mm") s.wireDMm = v;
         else if (k == "w_apex") s.wApex = v;
         else if (k == "bottom_width_frac") s.bottomFrac = v;
         else if (k == "plate_top_mm") s.plateTopMm = v;
         else if (k == "plate_bottom_mm") s.plateBottomMm = v;
         else if (k == "plate_len_mm") s.plateLenMm = v;
         else if (k == "long_top_mm") s.longTopMm = v;
         else if (k == "long_bottom_mm") s.longBottomMm = v;
         else if (k == "long_len_mm") s.longLenMm = v;
         else if (k == "plate_thickness_mm") s.plateThickMm = v;
         else if (k == "lip_mm") s.lipMm = v;
         else if (k == "lip_bend_deg") s.lipBendDeg = v;
         else if (k == "rest_angle_deg") s.restAngleDeg = v;
         else if (k == "open_stop_deg") s.openStopDeg = v;
         else if (k == "stop_arm_mm") s.stopArmMm = v;
         else if (k == "stop_e") s.stopE = v;
         else if (k == "bracket_edge_mm") s.bracketEdgeMm = v;
         else if (k == "mu_pivot") s.muPivot = v;
         else if (k == "density_kg_m3") s.density = v;
         else if (k == "switch") s.hasSwitch = lv != "none";
         else if (k == "switch_lead_deg") s.switchLeadDeg = v;
         else if (k == "switch_hyst_deg") s.switchHystDeg = v;
         else if (k == "switch_force_n") s.switchForceN = v;
         else if (k == "hold_angle_deg") s.holdAngleDeg = v;
         else if (k == "hold_speed_dps") s.holdSpeedDps = v;
         else if (k == "steel_e_gpa") s.steelEGpa = v;
         else if (k == "hit_window_deg") s.hitWindowDeg = v;
         else if (k == "rubber") { if (v == 0.0) ContactSystem::NoticeRetired("rubber = 0 ([Gates] / [Gate:<name>]) is ignored: no stock path on the unified engine"); }   // (once the opt-out to stock: a gate on the unified engine is always the hinged plate)
         else if (ContactHost::IsSurfaceKey(k)) {}   // the surface material's (ContactHost::LoadHardSurfaceSettings reads it)
      });
   }

   // Jet bumper settings over `p` (docs/unified-physics/JetBumperDesign.txt section 5): [Bumpers] for all, then [Bumper:<name>]. Lengths in mm, masses in g, spring rates in N/mm unless the key says otherwise.
   // ignored: the keys the model on the group step does not have (the old loop's own step, the spoon as a body, the way back to stock), for the caller to tell (rule 8)
   // Then the checks (rule 8: each told once per table start, WARN and on screen; the reader runs twice, physics and render, so both take the same values): skirt_clearance_mm
   // not above 0 (no tilt, beta_f 0, a division by 0 in K_F) and, massless, skirt_threshold_n or skirt_damping_ns_per_m below 0 (a pull, an energy source) and skirt_full_tilt_n giving
   // K_F <= 0 (V not convex: the full tilt at or under the threshold's share) take their keys' defaults; massless, the with-mass skirt's keys set in the ini are listed as not used
   inline void LoadBumper(JetBumper::Params &p, const std::filesystem::path &file, const std::string &name, std::string *const ignored = nullptr)
   {
      using JetBumper::DriveMode;
      std::string withMass;   // the with-mass skirt's keys set here (its springs, spoon, cone and switch hysteresis): unused under skirt_massless 1
      ReadSections(file, "bumpers", "bumper:" + name, [&](const std::string &k, double v, const std::string &lv) {
         if (k == "skirt_spring_n_per_mm" || k == "skirt_spring_preload_n" || k == "skirt_spring_radius_mm" || k == "skirt_damping_zeta" || k == "spoon_spring_n_per_mm"
             || k == "spoon_spring_preload_n" || k == "spoon_damping_zeta" || k == "spoon_cone_radius_mm" || k == "spoon_cone_depth_mm" || k == "switch_hyst_mm")
            withMass += (withMass.find(" " + k + ",") == std::string::npos ? " " + k + "," : std::string());
         if (k == "body_dia_mm") p.bodyDiaMm = v;
         else if (k == "body_height_mm") p.bodyTopMm = v;
         else if (k == "skirt_dia_mm") p.skirtOdMm = v;
         else if (k == "skirt_inner_dia_mm") p.skirtInnerDiaMm = v;
         else if (k == "skirt_t_inner_mm") p.skirtTInnerMm = v;
         else if (k == "skirt_t_edge_mm") p.skirtTEdgeMm = v;
         else if (k == "skirt_clearance_mm") p.skirtClearanceMm = v;
         else if (k == "lip_dia_mm") p.lipDiaMm = v;
         else if (k == "stem_length_mm") p.stemLenMm = v;
         else if (k == "stem_dia_mm") p.stemDiaMm = v;
         else if (k == "stem_tip_radius_mm") p.tipRadiusMm = v;
         else if (k == "spoon_cone_radius_mm") p.coneRadiusMm = v;
         else if (k == "spoon_cone_depth_mm") p.coneDepthMm = v;
         else if (k == "ring_od_mm") p.ringOdMm = v;
         else if (k == "ring_id_mm") p.ringIdMm = v;
         else if (k == "ring_thickness_mm") p.ringSheetMm = v;
         else if (k == "ring_rise_mm") p.ringRiseMm = v;
         else if (k == "ring_mid_rest_mm") p.ringMidRestMm = v;
         else if (k == "ring_stroke_mm") p.ringStrokeMm = v;
         else if (k == "own_step_us" || k == "spoon_mass_g" || k == "spoon_travel_mm" || k == "physical") { if (ignored != nullptr) *ignored += " " + k; }
         else if (k == "skirt_mass_g") p.skirtMass = v * 1e-3;
         else if (k == "ring_assembly_mass_g") p.ringMass = v * 1e-3;
         else if (k == "skirt_spring_n_per_mm") p.skirtKNPerM = v * 1e3;
         else if (k == "skirt_spring_preload_n") p.skirtPreloadN = v;
         else if (k == "skirt_spring_radius_mm") p.springRadiusMm = v;
         else if (k == "skirt_damping_zeta") p.skirtZeta = v;
         else if (k == "spoon_spring_n_per_mm") p.spoonKNPerM = v * 1e3;
         else if (k == "spoon_spring_preload_n") p.spoonPreloadN = v;
         else if (k == "spoon_damping_zeta") p.spoonZeta = v;
         else if (k == "return_spring_n_per_mm") p.returnKNPerM = v * 1e3;
         else if (k == "return_spring_preload_n") p.returnPreloadN = v;
         else if (k == "ring_friction_ns_per_m") p.ringViscousNsPerM = v;
         else if (k == "ring_rest_stop_e") p.ringRestE = v;
         else if (k == "ring_coil_stop_e") p.ringCoilE = v;
         else if (k == "ring_rest_stop_e_mpa") p.ringRestEMpa = v;
         else if (k == "switch_close_mm") p.switchCloseMm = v;
         else if (k == "switch_hyst_mm") p.switchHystMm = v;
         else if (k == "skirt_massless") p.skirtMassless = v != 0.0 ? 1 : 0;   // (JetBumperDesign 2.2R: 1 the massless skirt, 0 the skirt with mass; JetBumper::Params)
         else if (k == "skirt_threshold_n") p.skirtThresholdN = v;
         else if (k == "skirt_full_tilt_n") p.skirtFullTiltN = v;
         else if (k == "skirt_damping_ns_per_m") p.skirtDampingNsPerM = v;   // (2.2R b2-9: the tilt damper, N s/m at the rim; JetBumper::Params)
         else if (k == "coil_drive") p.mode = lv == "held" ? DriveMode::Held : lv == "external" ? DriveMode::External : DriveMode::Pulse;
         else if (k == "pulse_ms") p.pulseMs = v;
         else if (k == "jet_coil_delay_ms") p.coilDelayMs = std::max(v, 0.0);
         else if (k == "coil") { if (lv != "ae-23-800") PLOGW << "Bumper " << name << ": coil '" << lv << "' is not in the table (only AE-23-800); set coil_r_ohm, coil_l_air_mh, coil_l_arm_mh, coil_bobbin_mm, coil_x0 instead"; }
         else if (k == "coil_v_supply") p.coil.vSupply = v;
         else if (k == "coil_r_ohm") p.coil.rOhm = v;
         else if (k == "coil_l_air_mh") p.coil.lAirMH = v;
         else if (k == "coil_l_arm_mh") p.coil.lArmMH = v;
         else if (k == "coil_bobbin_mm") p.coil.bobbinMm = v;
         else if (k == "coil_x0") p.coil.x0 = v;
         else if (k == "coil_plunger_closed_frac") p.plungerClosedFrac = v;
         else if (k == "plastic_e_mpa") p.plasticEMpa = v;
         else if (k == "plastic_restitution") p.plasticE = v;
         else if (k == "plastic_mu") p.plasticMu = v;
         else if (k == "steel_restitution") p.steelRingE = v;
         else if (k == "steel_mu") p.steelMu = v;
      });
      const JetBumper::Params def;   // (the keys' defaults)
      const std::string who = "Bumper " + name + ": ";
      if (!(p.skirtClearanceMm > 0.0))
      {
         ContactSystem::NoticeRetired(who + "skirt_clearance_mm = " + std::to_string(p.skirtClearanceMm) + " is not above 0 (the skirt could not tilt): the default " + std::to_string(def.skirtClearanceMm) + " is used");
         p.skirtClearanceMm = def.skirtClearanceMm;
      }
      if (p.skirtMassless == 0)
         return;
      if (!(p.skirtThresholdN >= 0.0))
      {
         ContactSystem::NoticeRetired(who + "skirt_threshold_n = " + std::to_string(p.skirtThresholdN) + " is below 0 (a pull at rest): the default " + std::to_string(def.skirtThresholdN) + " is used");
         p.skirtThresholdN = def.skirtThresholdN;
      }
      if (!(p.skirtDampingNsPerM >= 0.0))
      {
         ContactSystem::NoticeRetired(who + "skirt_damping_ns_per_m = " + std::to_string(p.skirtDampingNsPerM) + " is below 0 (a damper that gives energy): the default " + std::to_string(def.skirtDampingNsPerM) + " is used");
         p.skirtDampingNsPerM = def.skirtDampingNsPerM;
      }
      if (!(JetBumper::SkirtKF(p) > 0.0))
      {
         const double full = p.skirtFullTiltN;
         p.skirtFullTiltN = def.skirtFullTiltN;
         const bool thr = !(JetBumper::SkirtKF(p) > 0.0);   // (still not convex with the default: the threshold is above it, its default too)
         if (thr)
            p.skirtThresholdN = def.skirtThresholdN;
         ContactSystem::NoticeRetired(who + "skirt_full_tilt_n = " + std::to_string(full) + " is not above the threshold's share at the full tilt (K_F <= 0, the tilt's resistance not convex): the default "
                                      + std::to_string(def.skirtFullTiltN) + (thr ? " is used, and skirt_threshold_n's default " + std::to_string(def.skirtThresholdN) : std::string(" is used")));
      }
      if (!withMass.empty())
      {
         withMass.pop_back();
         ContactSystem::NoticeRetired(who + "skirt_massless = 1 does not use the with-mass skirt's" + withMass + " (the part's speed and energy bounds still read the skirt spring's two)");
      }
   }

   inline void LoadSpinner(SpinnerModel::Settings &s, const std::filesystem::path &file, const std::string &name)
   {
      ReadSections(file, "spinners", "spinner:" + name, [&](const std::string &k, double v, const std::string &lv) {
         if (k == "blade_height_mm") s.heightMm = v;
         else if (k == "blade_thickness_mm") s.thickMm = v;
         else if (k == "offset_mm") s.offsetMm = v;
         else if (k == "pivot_height_mm") s.pivotHeightMm = v;
         else if (k == "wire_d_mm") s.wireDMm = v;
         else if (k == "density_kg_m3") s.density = v;
         else if (k == "mu_pivot") { s.muPivot = v; s.muPivotSpring = v; }
         else if (k == "switch") s.sw = lv == "none" ? SpinnerModel::Switch::None : lv == "opto" ? SpinnerModel::Switch::Opto : lv == "micro" ? SpinnerModel::Switch::Micro : SpinnerModel::Switch::Leaf;
         else if (k == "switch_angle_deg") s.switchAngleDeg = v;
         else if (k == "opto_half_width_deg") s.optoHalfWidthDeg = v;
         else if (k == "cam_r_mm") s.camRMm = v;
         else if (k == "contact_half_deg") s.contactHalfDeg = v;
         else if (k == "closed_half_deg") s.closedHalfDeg = v;
         else if (k == "hyst_deg") s.hystDeg = v;
         else if (k == "leaf_force_n") s.leafForceN = v;
         else if (k == "micro_force_n") s.microForceN = v;
         else if (k == "micro_k_n_per_m") s.microKNPerM = v;
         else if (k == "switch_loss_ns_per_m") s.switchLossNsPerM = v;
         else if (k == "stop_arm_mm") s.stopArmMm = v;
         else if (k == "stop_e") s.stopE = v;
         else if (k == "bracket_edge_mm") s.bracketEdgeMm = v;
         else if (k == "steel_e_gpa") s.steelEGpa = v;
         else if (k == "hit_window_deg") s.hitWindowDeg = v;
         else if (k == "rubber") { if (v == 0.0) ContactSystem::NoticeRetired("rubber = 0 ([Spinners] / [Spinner:<name>]) is ignored: no stock path on the unified engine"); }   // (once the opt-out to stock: a spinner on the unified engine is always the hinged plate)
         else if (ContactHost::IsSurfaceKey(k)) {}   // the surface material's (ContactHost::LoadHardSurfaceSettings reads it)
      });
   }

   // Stand-up target settings over `s` (runs/2026-11-19-standup-p2/design.md section 1; the comment beside each in StandupFace::Settings): [Targets] for all, then [Target:<name>].
   // The surface material's keys and rubber (1 = a rubber surface) are read by the host's loader. Unknown keys are ignored
   inline void LoadTarget(StandupFace::Settings &s, const std::filesystem::path &file, const std::string &name)
   {
      ReadSections(file, "targets", "target:" + name, [&](const std::string &k, double v, const std::string &) {
         if (k == "face_travel") s.faceTravel = v != 0.0;               // 1 = the face travels on its blade; 0 = the fixed face of piece 1
         else if (k == "blade_thickness_in") s.bladeThicknessIn = v;    // the blade's thickness, in (0.020; 0.025 the stiffer blade)
         else if (k == "blade_lever_in") s.bladeLeverIn = v;            // the blade's clamp to the face centre, in (1.625)
         else if (k == "drop_model") {}   // a drop target's (LoadDropModel)
         else if (k == "rubber") {}   // (rubber = 1 makes a target a rubber surface, 0 or absent a hard surface: ContactHost::LoadHardSurfaceSettings)
         else if (ContactHost::IsSurfaceKey(k)) {}   // the surface material's (ContactHost::LoadHardSurfaceSettings reads it)
      });
   }

   // Drop target model (runs/2026-11-21-simple-drop/design.md section 3e): [Targets] for all, then [Target:<name>].
   //   drop_model = 1: the simple interim model on the unified path (droptargetsimple.h; the default while it is tested; the key stays for the enhanced model).
   //   0 once meant stock: retired, told once per table start and ignored (DevelopmentRules 6: no stock path on the unified engine)
   inline int LoadDropModel(const std::filesystem::path &file, const std::string &name)
   {
      int model = 1;
      ReadSections(file, "targets", "target:" + name, [&](const std::string &k, double v, const std::string &) {
         if (k == "drop_model") model = v != 0.0 ? 1 : 0;
      });
      if (model == 0)
         ContactSystem::NoticeRetired("drop_model = 0 is ignored: no stock path on the unified engine");
      return 1;
   }

   // Wire trigger settings over `s` (runs/2026-11-03-switch-requirements/design-wire.md topic 4): [Triggers] for all, then [Trigger:<name>]. Lengths in mm, forces in N.
   inline void LoadWireSwitch(WireSwitchGroup::Settings &s, const std::filesystem::path &file, const std::string &name)
   {
      ReadSections(file, "triggers", "trigger:" + name, [&](const std::string &k, double v, const std::string &) {
         if (k == "heightoffset_mm") s.heightOffsetMm = v;
         else if (k == "stop_below_mm") s.stopBelowMm = v;
         else if (k == "close_mm") s.closeMm = v;
         else if (k == "release_mm") s.releaseMm = v;
         else if (k == "spring_n") s.springN = v;
         else if (k == "spring_full_n") s.springFullN = v;
         else if (k == "wire_d_mm") s.wireDMm = v;
         else if (k == "bend_step_deg") s.bendStepDeg = v;   // (WireSwitchGroup::Settings: the 1.3 mm bends' largest piece, deg; 5 = the shapes before 2026-11-09)
         else if (k == "arch_step_deg") s.archStepDeg = v;   // (WireSwitchGroup::Settings: D's arch's largest piece, deg; 5 = the shape before 2026-11-09)
         else if (k == "wire_model" || k == "wire_sum")   // removed 2026-11-05 (the wire has its mass; hinge_piece_sum is the union): read and ignored
         {
         }
         else if (k == "wire_bend")   // removed 2026-11-10 (the wire always bends in every direction; runs/2026-11-09-wire-bend/design.md): read and ignored
         {
         }
         else if (ContactHost::IsSurfaceKey(k)) {}   // the surface material's (ContactHost::LoadHardSurfaceSettings reads it)
      });
   }

   // Button trigger settings over `s` (runs/2026-11-10-rollover/design.md section 2S; the comment beside each in ButtonCap::Settings): [Triggers] for all, then [Trigger:<name>].
   // Lengths in mm, forces in N, mass in g. [Triggers] is shared with the wire triggers: their keys are theirs, not reported here.
   inline void LoadButtonCap(ButtonCap::Settings &s, const std::filesystem::path &file, const std::string &name)
   {
      ReadSections(file, "triggers", "trigger:" + name, [&](const std::string &k, double v, const std::string &) {
         if (k == "rest_mm") s.restMm = v;
         else if (k == "close_mm") s.closeMm = v;
         else if (k == "spring_n") s.springN = v;
         else if (k == "spring_full_n") s.springFullN = v;
         else if (k == "corner_mm") s.cornerMm = v;
         else if (k == "mass_g") s.massG = v;
         else if (k == "stop_e") s.stopE = v;
         else if (k == "cap_h_mm") s.capHMm = v;
         else if (k == "heightoffset_mm" || k == "stop_below_mm" || k == "release_mm" || k == "wire_d_mm" || k == "bend_step_deg" || k == "arch_step_deg" || k == "wire_model" || k == "wire_sum" || k == "wire_bend") {}   // (the wire triggers')
         else if (ContactHost::IsSurfaceKey(k)) {}   // the surface material's (ContactHost::LoadHardSurfaceSettings reads it)
      });
   }
}

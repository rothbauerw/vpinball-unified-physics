// license:GPLv3+

#include "core/stdafx.h"
#include "physics/hitball.h"
#include "parts/pintable.h"
#include "physics/physicsini.h"
#include "physics/groupstep.h"
#include "physics/contactsystem.h"
#include "physics/coresurfaces.h"
#include "physics/materials.h"
#include "ui/live/LiveUI.h"
#include <set>
#include <filesystem>
#include <fstream>

namespace
{
   std::string Trim(const std::string& s)
   {
      const size_t a = s.find_first_not_of(" \t\r\n");
      return a == std::string::npos ? std::string() : s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
   }

   std::string Lower(std::string s)
   {
      for (char& c : s)
         c = (char)tolower((unsigned char)c);
      return s;
   }

   void ClampKey(const char* key, double& v, const double lo, const double hi)
   {
      const double was = v;
      v = std::min(std::max(v, lo), hi);
      if (v != was)
         PLOGW << "Contact settings: " << key << " = " << was << " is out of range, using " << v;
   }

   // [Contact] keys of the paths deleted in P4 (to-do 1.33, 2026-11-23: the per-patch path is the only one) and with the stored zero (reads piece 5: joint_zero_floor). Kept only so a file that still names one is told it is ignored
   // (rule 8): each line read, any value, one WARN and one notice per table start (ContactSystem::NoticeRetired); never acted on
   constexpr const char* RETIRED_CONTACT[] = { "multi_contact", "patch_contacts", "patch_friction", "peak_slope", "level_stiffness", "link_windows", "patch_zero", "target_patches", "joint_zero_floor" };

   void LoadContactSettings(ContactSettings& s, const std::filesystem::path& file)
   {
      std::ifstream in(file);
      if (!in)
         return;
      std::string line, section;
      while (std::getline(in, line))
      {
         const size_t c = line.find_first_of("#;");
         if (c != std::string::npos)
            line.resize(c);
         line = Trim(line);
         if (line.empty())
            continue;
         if (line.front() == '[' && line.back() == ']')
         {
            section = Lower(Trim(line.substr(1, line.size() - 2)));
            continue;
         }
         if (section != "contact")
            continue; // table-wide settings only for now: [Contact] of vpx_physics.ini
         const size_t eq = line.find('=');
         const std::string key = eq == std::string::npos ? std::string() : Lower(Trim(line.substr(0, eq)));
         const std::string val = eq == std::string::npos ? std::string() : Trim(line.substr(eq + 1));
         const std::string v = Lower(val);
         const bool on = (v == "1" || v == "true" || v == "yes" || v == "on");
         char* end = nullptr;
         const double d = strtod(val.c_str(), &end);
         const bool num = end != val.c_str();
         if (Materials::IsRowKey(section, key))   // a material value: read into its row (LoadMaterials)
            continue;
         if (key == "enable")
            s.enable = on;
         else if (key == "twist")
            s.twist = on;
         else if (key == "mu_dynamic_ratio" && num)
            s.muDynamicRatio = d;
         else if (key == "pin_memory")
            s.pinMemory = on;
         else if (std::find(std::begin(RETIRED_CONTACT), std::end(RETIRED_CONTACT), key) != std::end(RETIRED_CONTACT))
            ContactSystem::NoticeRetired("[Contact] " + key + " = " + val + " is retired and ignored: " + (key == "joint_zero_floor" ? "no contact keeps a zero point (reads piece 5)" : "the per-patch path always runs"));
         else if (key == "static_model")   // removed 2026-11-10 (the old island loop is gone: every static surface is on the group step; runs/2026-11-10-old-loop/design.md): read and ignored
         {
         }
         else if (key == "roll_smooth_rad_s" && num)
            s.rollSmoothRadS = d;
         else if (key == "roll_model" && num)
         {
            double m = d;
            ClampKey("roll_model", m, 0.0, 1.0);
            s.rollModel = (int)std::lround(m);
         }
         else if (key == "eps_rest_um" && num)
         {
            double m = d;
            ClampKey("eps_rest_um", m, 1e-4, 100.0);
            s.epsRestUm = m;
         }
         else if (key == "step_swing_cap")
            s.stepSwingCap = on;
         else if (key == "gap_turn")
            s.gapTurn = on;
         else if (key == "ball_guess_kept")
            s.ballGuessKept = on;
         else if (key == "lever_roll_slope")
            s.leverRollSlope = on;
         else if (key == "twist_slope")
            s.twistSlope = on;
         else if (key == "push_average")
            s.pushAverage = on;
         else if (key == "damping_integral")
            s.dampingIntegral = on;
         else if (key == "rolling_patch")
            s.rollingPatch = on;
         else if (key == "stick_zone_trial")
            s.stickZoneTrial = on;
         else if (key == "friction_edge")
            s.frictionEdge = on;
         else if (key == "edge_guess_switch")
            s.edgeGuessSwitch = on;
         else if (key == "gonzalez_mass")
            s.gonzalezMass = on;
         else if (key == "physics_defaults")
            s.physicsDefaults = on;
         else if (key == "grip_in_step")
            s.gripInStep = on;
         else if (key == "patch_path")
            s.patchPath = on;
         else if (key == "hinge_piece_sum" || key == "wire_bars" || key == "term_arrival" || key == "damp_dir_slope" || key == "end_grad_slope" || key == "term_force_rows" || key == "term_energy")   // retired 2026-12-13 (wireplan piece C): the union terms and their settings deleted (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] " + key + " = " + val + " is retired and ignored: a hinge part's wires are always read as bars and joints, one merged contact");
         else if (key == "touch_predict")
            s.touchPredict = on;
         else if (key == "slope_fix" || key == "level_slope")   // retired 2026-12-15 (brief_delslope): both slopes always taken (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] " + key + " = " + val + " is retired and ignored: every push takes its Newton column from its end depth's gradient, a level form of 2 or more end patches its own gradient, a disc face its point speed's slope");
         else if (key == "slow_touch")
            s.slowTouch = on;
         else if (key == "contact_identity" || key == "pressed_all" || key == "part_contacts")   // retired 2026-12-14 (ContactIdentityDesign 6): the old friction grouping (FrictionGroups, link windows, B-lin, the piece memory) deleted (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] " + key + " = " + val + " is retired and ignored: every contact takes its own friction group (contact identity)");
         else if (key == "soft_cut")
            s.softCut = on;
         else if (key == "soft_sink")
            s.softSink = on;
         else if (key == "lasting_rule")
            s.lastingRule = on;
         else if (key == "hit_event")
            s.hitEvent = on;
         else if (key == "compact_contact")
            s.compactContact = on;
         else if (key == "rim_cells")   // (ContactSettings::rimCells: a ring contact's friction by fixed rim cells)
            s.rimCells = on;
         else if (key == "born_depth")   // (ContactSettings::bornDepth: a born ring span / rim cell group's start depth from its own depth function)
            s.bornDepth = on;
         else if (key == "outward_only")   // (ContactSettings::outwardOnly: a surface marked outward-only at load builds no step-start list)
            s.outwardOnly = on;
         else if (key == "entries_one_place")   // (ContactSettings::entriesOnePlace: a flipper's or hinge side's step-start entries built at the step start, not in its reads)
            s.entriesOnePlace = on;
         else if (key == "entries_carried")   // (ContactSettings::entriesCarried: a listed piece's true end gap at the touch check; the accepted end's entries carried to the next step's start)
            s.entriesCarried = on;
         else if (key == "cycle_start_carry")   // (ContactSettings::cycleStartCarry: a cycle's start keeps the last kept end's entries, measuring only pieces new to the set; StepListDesign 10g P2a)
            s.cycleStartCarry = on;
         else if (key == "far_kept")   // (ContactSettings::farKept: an untouched fixed surface's step-start read skipped while its kept gap's bound is beyond reach; StepListDesign 11 P3a)
            s.farKept = on;
         else if (key == "static_features" || key == "static_curves" || key == "slide_features")   // retired 2026-12-10: the feature read (curved features and translating meshes with it) is the one mesh read (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] " + key + " = " + val + " is retired and ignored: every mesh is read by its features");
         else if (key == "mesh_curves")
            s.meshCurves = on;
         else if (key == "bat_table")
            s.batTable = on;
         else if (key == "cup_shapes")
            s.cupShapes = on;
         else if (key == "author_curves")   // retired 2026-12-09: the author curves build deleted, to be designed again (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] author_curves = " + val + " is retired and ignored: author curves are not read (to be designed again)");
         else if (key == "newton_energy_tol")
            s.newtonEnergyTol = on;
         else if (key == "newton_energy_lim_uj" && num)
         {
            double m = d;
            ClampKey("newton_energy_lim_uj", m, 1e-6, 1e4);
            s.newtonEnergyLimUj = m;
         }
         else if (key == "hit_points" && num)
         {
            double m = d;
            ClampKey("hit_points", m, 1.0, 1000.0);
            s.hitPoints = (int)std::lround(m);
         }
         else if (key == "hit_law_end")   // reads piece 5 (lead 22, 2026-12-07): its opening (LawOpen) needs the zero point, which is gone: treated as off until decided
         {
            s.hitLawEnd = false;
            if (on)
               ContactSystem::NoticeRetired("[Contact] hit_law_end = " + val + " is not supported without zero points; treated as off until decided");
         }
         else if (key == "squash_first")
            s.squashFirst = on;
         else if (key == "law_fixes")
            s.lawFixes = on;
         else if (key == "core_surfaces" && num)   // core piece 2 + static features piece 1 (CoreSurf::g_on, coresurfaces.h: 0 off, nothing built; 1 (default) build the held surfaces and the features at load; 2 also the geometry and feature checks); a load-time setting
            CoreSurf::g_on = std::clamp((int)std::lround(d), 0, 2);
         else if (key == "local_hit")   // reads piece 5 (lead 22, 2026-12-07): its end opens the contact (LawOpen), which needs the zero point: treated as off until decided
         {
            s.localHit = false;
            if (on)
               ContactSystem::NoticeRetired("[Contact] local_hit = " + val + " is not supported without zero points; treated as off until decided");
         }
         else if (key == "local_hit_steps" && num)
         {
            double m = d;
            ClampKey("local_hit_steps", m, 1.0, 10000.0);
            s.localHitSteps = m;
         }
         else if (key == "local_hit_pair_steps" && num)
         {
            double m = d;
            ClampKey("local_hit_pair_steps", m, 1.0, 10000.0);
            s.localHitPairSteps = m;
         }
         else if (key == "local_hit_hold" && num)
         {
            double m = d;
            ClampKey("local_hit_hold", m, 1.0, 1000.0);
            s.localHitHold = m;
         }
         else if (key == "touchable_faces")
            s.touchableFaces = on;
         else if (key == "cord_held_reff")   // retired: every island holds the radius (rule 8 notice, never acted on)
            ContactSystem::NoticeRetired("[Contact] cord_held_reff = " + val + " is retired and ignored: every contact holds its radius from touch start");
         else if (key == "part_guess_accel")
            s.partGuessAccel = on;
         else if (key == "step_model" && num)
         {
            double m = d;
            ClampKey("step_model", m, 0.0, 1.0);
            s.stepModel = (int)std::lround(m);
         }
         else if (key == "arrival_depth_um" && num)
            s.arrivalDepthUm = d;
         else if (key == "sleep")
            s.sleep = on;
         else if (key == "sleep_speed_mm_s" && num)
            s.sleepSpeedMmS = d;
         else if (key == "sleep_hold_ms" && num)
            s.sleepHoldMs = d;
         else if (key == "twist_patch_mm" && num)
            s.twistPatchMm = d;   // (a key not listed here is ignored)
      }
      if (!PhysicsIni::Active(file).contact)   // [Features] contact = 0 is the old enable = 0; stock engine: off
         s.enable = false;
      ClampKey("mu_dynamic_ratio", s.muDynamicRatio, 0.1, 1.0);
      ClampKey("rolling_resistance", s.rollingResistance, 0.0, 0.1);
      ClampKey("twist_patch_mm", s.twistPatchMm, 0.0, 5.0);
      ClampKey("ball_e_mpa", s.ballEMpa, 1000.0, 1.0e6);
      ClampKey("ball_nu", s.ballNu, 0.0, 0.49);
      ClampKey("ball_alpha", s.ballAlpha, 0.0, 1.0);
      ClampKey("ball_tan_delta", s.ballTanDelta, 0.0, 0.5);
      ClampKey("ball_mu", s.ballMu, 0.0, 1.5);
      ClampKey("ball_rolling_resistance", s.ballRollingResistance, 0.0, 0.1);
      ClampKey("arrival_depth_um", s.arrivalDepthUm, 0.1, 100.0);
      ClampKey("roll_smooth_rad_s", s.rollSmoothRadS, 0.001, 100.0);
      ClampKey("sleep_speed_mm_s", s.sleepSpeedMmS, 0.001, 10.0);
      ClampKey("sleep_hold_ms", s.sleepHoldMs, 1.0, 10000.0);
   }
}

namespace
{
   ContactSettings cur;
   std::filesystem::path path;   // the table's physics ini (PhysicsIni::FindUnified at StartPlay); empty = none, the defaults
   bool loaded = false;

   // what the group step takes from the keys: renewed whenever they are (GroupStep::EngineSettings, the settings of a part stepping alone)
   void Publish()
   {
      cur.ToStep(GroupStep::EngineSettings());
   }

   // [Materials] (materials.h): any row field, key row.field; unknown keys warned; the rows are written to the log. The rows start from their defaults at every load. The old
   // material keys of the plain part sections (materials.h kOldKeys) are read first as overrides of the rows they feed, each with a WARN and one on-screen notice per table
   // start naming the [Materials] key to use; [Materials] is read after them (it wins). Read before the parts load: their settings take their material values from the rows
   void LoadMaterials(const std::filesystem::path &file)
   {
      Materials::Reset();
      std::ifstream in(file);
      std::string line, cur, told, retired, retiredWhy;
      std::vector<std::pair<std::string, std::string>> rowKeys;
      while (in && std::getline(in, line))
      {
         const size_t c = line.find_first_of("#;");
         if (c != std::string::npos)
            line.resize(c);
         line = PhysicsIni::Trim(line);
         if (line.empty())
            continue;
         if (line.front() == '[' && line.back() == ']')
         {
            cur = PhysicsIni::Lower(PhysicsIni::Trim(line.substr(1, line.size() - 2)));
            continue;
         }
         const size_t eq = line.find('=');
         if (eq == std::string::npos)
            continue;
         const std::string key = PhysicsIni::Lower(PhysicsIni::Trim(line.substr(0, eq))), v = PhysicsIni::Lower(PhysicsIni::Trim(line.substr(eq + 1)));
         if (cur == "materials")
            rowKeys.emplace_back(key, v);
         else if (const Materials::OldKey *const o = Materials::FindOldKey(cur, key); o != nullptr && o->retired != nullptr)
         {
            // a retired key: applied to no row (materials.h kOldKeys)
            PLOGW << "Materials: [" << cur << "] " << key << " = " << v << " is retired and ignored: " << o->retired;
            retired += (retired.empty() ? "" : ", ") + std::string("[") + cur + "] " + key;
            retiredWhy = o->retired;
         }
         else
         {
            Materials::KeyResult r;
            std::string note;
            const std::string t = Materials::ApplyOldKey(cur, key, v, r, note);
            if (!t.empty())
            {
               PLOGW << "Materials: [" << cur << "] " << key << " = " << v << " is a material value: read as [Materials] " << t << " (set it there)";
               if (r == Materials::KeyResult::NotNumber)
                  PLOGW << "Materials: [" << cur << "] " << key << " = " << v << " is not a number: the default is kept";
               if (!note.empty())
                  PLOGW << "Materials: [" << cur << "] " << key << " = " << note;
               told += (told.empty() ? "" : ", ") + std::string("[") + cur + "] " + key + " -> " + t;
            }
         }
      }
      for (const auto &kv : rowKeys)
      {
         std::string note;
         const Materials::KeyResult r = Materials::ApplyKey(kv.first, kv.second, &note);
         if (r == Materials::KeyResult::Unknown)
            PLOGW << "Materials: unknown key " << kv.first << " = " << kv.second << " (ignored)";
         else if (r == Materials::KeyResult::NotNumber)
            PLOGW << "Materials: " << kv.first << " = " << kv.second << " is not a number: the default is kept";
         if (!note.empty())
            PLOGW << "Materials: " << kv.first << " = " << note;
      }
      if (!told.empty())
         ContactSystem::NoticeRetired("Material keys in part sections are read as [Materials] row.field: " + told);
      if (!retired.empty())
         ContactSystem::NoticeRetired("Retired material keys, ignored: " + retired + " (" + retiredWhy + ")");
      for (const Materials::Row &r : Materials::g_rows)
         PLOGI << "Material " << r.name << ": stiffness " << r.stiff << " MPa form " << (int)r.sform << " nu " << r.nu << ", damping form " << (int)r.dform << " alpha " << r.alpha << " e " << r.e
               << " at " << r.vRef << " m/s, tan_delta " << r.tanDelta << ", mu " << r.mu << ", rolling " << r.rolling << " (against " << r.partner << "; " << r.source << ")";
   }

   void LoadNow()
   {
      LoadMaterials(path);   // (first: the settings below take the ball pair's and the rolling floor's defaults from the rows)
      ContactSettings s;
      LoadContactSettings(s, path);
      cur = s;
      Publish();
      PLOGI << "Contact settings loaded from " << path.string() << ": " << (s.enable ? "on" : "off") << ", dynamic ratio " << s.muDynamicRatio << ", pin_memory " << (s.pinMemory ? 1 : 0)
            << ", rolling resistance " << s.rollingResistance << ", twist " << (s.twist ? "on" : "off") << " patch " << s.twistPatchMm << " mm, roll_model " << s.rollModel << ", step_model " << s.stepModel << ", step_swing_cap " << (s.stepSwingCap ? 1 : 0) << ", gap_turn " << (s.gapTurn ? 1 : 0) << ", ball_guess_kept " << (s.ballGuessKept ? 1 : 0) << ", eps_rest_um " << s.epsRestUm << ", lever_roll_slope " << (s.leverRollSlope ? 1 : 0) << ", twist_slope " << (s.twistSlope ? 1 : 0) << ", push_average " << (s.pushAverage ? 1 : 0) <<", gonzalez_mass " << (s.gonzalezMass ? 1 : 0) << ", physics_defaults " << (s.physicsDefaults ? 1 : 0) << ", damping_integral " << (s.dampingIntegral ? 1 : 0) << ", rolling_patch " << (s.rollingPatch ? 1 : 0) << ", stick_zone_trial " << (s.stickZoneTrial ? 1 : 0) << ", friction_edge " << (s.frictionEdge ? 1 : 0) << ", edge_guess_switch " << (s.edgeGuessSwitch ? 1 : 0) << ", patch_path " << (s.patchPath ? 1 : 0) << ", grip_in_step " << (s.gripInStep ? 1 : 0) << ", part_guess_accel " << (s.partGuessAccel ? 1 : 0) << ", touch_predict " << (s.touchPredict ? 1 : 0) << ", slow_touch " << (s.slowTouch ? 1 : 0) << ", soft_cut " << (s.softCut ? 1 : 0) << ", soft_sink " << (s.softSink ? 1 : 0) << ", touchable_faces " << (s.touchableFaces ? 1 : 0) << ", lasting_rule " << (s.lastingRule ? 1 : 0) << ", hit_event " << (s.hitEvent ? 1 : 0) << ", compact_contact " << (s.compactContact ? 1 : 0) << ", newton_energy_tol " << (s.newtonEnergyTol ? 1 : 0) << ", newton_energy_lim_uj " << s.newtonEnergyLimUj << ", hit_points " << s.hitPoints << ", hit_law_end " << (s.hitLawEnd ? 1 : 0) << ", squash_first " << (s.squashFirst ? 1 : 0) << ", law_fixes " << (s.lawFixes ? 1 : 0) << ", local_hit " << (s.localHit ? 1 : 0) << ", local_hit_steps " << s.localHitSteps << ", local_hit_pair_steps " << s.localHitPairSteps << ", local_hit_hold " << s.localHitHold << ", mesh_curves " << (s.meshCurves ? 1 : 0) << ", bat_table " << (s.batTable ? 1 : 0) << ", rim_cells " << (s.rimCells ? 1 : 0) << ", cup_shapes " << (s.cupShapes ? 1 : 0) << ", born_depth " << (s.bornDepth ? 1 : 0) << ", outward_only " << (s.outwardOnly ? 1 : 0) << ", entries_one_place " << (s.entriesOnePlace ? 1 : 0) << ", entries_carried " << (s.entriesCarried ? 1 : 0) << ", cycle_start_carry " << (s.cycleStartCarry ? 1 : 0) << ", far_kept " << (s.farKept ? 1 : 0);
   }
}

// The start of a play, before any part is built: [Contact] as the file is now, nothing kept from the last play or table. Read once here; while playing, only a change of the file
// seen when the playfield window gains focus reads it again (Reload, from ContactSystem::ReloadChangedIni): no physics path looks at the file.
void ContactSettings::StartPlay(const std::filesystem::path& tableFile)
{
   Materials::Reset();   // the material rows: nothing kept from the last table (no file: the defaults)
   cur = ContactSettings();
   CoreSurf::Reset();   // core piece 2: nothing kept from the last table; core_surfaces 1 (default) unless the file sets it
   CoreSurf::g_on = 1;
   path = PhysicsIni::FindUnified(tableFile);
   loaded = true;
   if (!path.empty())
      LoadNow();
   else
      cur.enable = PhysicsIni::Active(std::filesystem::path()).contact;   // no file: the defaults (off on the stock engine)
   Publish();
}

// Live tuning: the table's physics ini changed (ContactSystem::ReloadChangedIni, on focus gain, between frames): [Contact] read again
void ContactSettings::Reload()
{
   if (loaded && !path.empty())
      LoadNow();
}

// The group step's settings from [Contact], and its floor: a step that cannot be solved gives up at hMin (in real time it must not spend the frame halving; the fixed-step reference may)
void ContactSettings::ToStep(GroupStep::Settings& s) const
{
   s.rollSmooth = rollSmoothRadS;
   s.rollModel = rollModel;
   s.stepModel = stepModel;
   s.swingCap = stepSwingCap;
   s.gapTurn = gapTurn;
   s.touchPredict = touchPredict;
   s.slowTouch = slowTouch;
   s.softCut = softCut;
   s.bornDepth = bornDepth;
   s.lastingRule = lastingRule;
   s.compactContact = compactContact;
   CoreSurf::g_rimCells = rimCells;   // (rim_cells: read by the ring read and the held set's links, CoreSurf)
   CoreSurf::g_outwardOnly = outwardOnly;   // (outward_only: read by every step-start entry code, CoreSurf::OutwardSkip)
   CoreSurf::g_entriesOnePlace = entriesOnePlace;   // (entries_one_place: read by the flipper's and hinge's TableHit and the step-start entry code, EntriesOf)
   s.entriesOnePlace = entriesOnePlace;   // (and by the group: the cycle lists built before the step's start, CycleListsNow)
   s.entriesCarried = entriesCarried;   // (entries_carried: the group's touch check and Accept, piece S3)
   s.cycleStartCarry = cycleStartCarry;   // (cycle_start_carry: the group's cycle start, SlowForces, and Accept's set ids, P2a)
   s.farKept = farKept;   // (far_kept: the group's step start, SlowForces, and attempt start, BeginAttempt, P3a)
   s.newtonEnergyTol = newtonEnergyTol;
   s.newtonELim = newtonEnergyLimUj * 1e-6;
   s.hitEvent = hitEvent;
   s.hitPoints = hitPoints;
   s.hitLawEnd = hitLawEnd;
   s.squashFirst = squashFirst;
   s.localHit = localHit;
   ContactLaw::g_lawFixes = lawFixes;   // (the one law's forms: a global of the law, read by every Law)
   s.localHitSteps = localHitSteps;
   s.localHitPairSteps = localHitPairSteps;
   s.localHitHold = localHitHold;
   s.leverRollSlope = leverRollSlope;
   s.twistSlope = twistSlope;
   s.pushAverage = pushAverage;
   s.gonzalezMass = gonzalezMass;
   s.dampingIntegral = dampingIntegral;
   s.rollingPatch = rollingPatch;
   s.stickZoneTrial = stickZoneTrial;
   s.frictionEdge = frictionEdge;
   s.edgeGuessSwitch = edgeGuessSwitch;
   s.patchPath = patchPath;
   s.gripInStep = gripInStep;
   s.partGuessAccel = partGuessAccel;
   s.epsRest = epsRestUm * 1e-6;   // (0.1 um gives 1e-7 m exactly, the Settings default)
   s.hMin = GroupStep::GroupFixedStepS() > 0.0 ? 1e-9 : 2e-6;
   // VPX_STEP_SCALE (GroupStep::GroupStepScale): every accuracy limit of the step k times its own, epsRest by k^2 (k on its step). From the Settings defaults, not s: s is set again at every
   // island use and ini reload. k = 1 leaves s as it is.
   const double k = GroupStep::GroupStepScale();
   if (k != 1.0)
   {
      static const GroupStep::Settings d;
      s.omegaH = d.omegaH * k;
      s.omegaHRest = d.omegaHRest * k;
      s.arrivalShare = d.arrivalShare * k;
      s.turnMaxRad = d.turnMaxRad * k;
      s.tauShare = d.tauShare * k;
      s.fieldShare = d.fieldShare * k;
      s.epsRest *= k * k;
   }
   static bool logged = false;   // once a run, so its log shows what ran
   if (!logged)
   {
      logged = true;
      PLOGI << "Step scale " << k << " (VPX_STEP_SCALE): omegaH " << s.omegaH << ", omegaHRest " << s.omegaHRest << ", epsRest " << s.epsRest * 1e6 << " um, arrivalShare " << s.arrivalShare
            << ", turnMaxRad " << s.turnMaxRad << ", tauShare " << s.tauShare << ", fieldShare " << s.fieldShare << ", old loop omega * h " << 0.2 * k << " / " << 0.8 * k
            << (GroupStep::GroupFixedStepS() > 0.0 ? "; VPX_GROUP_HFIX is set: the fixed step wins, the scale has no effect" : "");
   }
}

const ContactSettings& ContactSettings::Get()
{
   if (g_pplayer != nullptr && !loaded)   // (asked before the table's SetTable: the table's file, read once)
      StartPlay(g_pplayer->m_ptable != nullptr ? g_pplayer->m_ptable->m_filename : std::filesystem::path());
   return cur;
}

bool UsePhysicsDefaults(const PinTable *const table, const Material *const mat, const char *const kind, const std::string &name, const float elasticity, const float falloff, const float friction, HitObject *const obj)
{
   if (!table->IsDummyMaterial(mat) || !ContactSystem::Unified() || !ContactSettings::Get().physicsDefaults)
      return false;
   obj->m_elasticity = elasticity;
   if (falloff >= 0.f)
      obj->m_elasticityFalloff = falloff;
   obj->SetFriction(friction);
   static const void *play = nullptr;   // the notice: once per object and play (an object makes many hit objects)
   static std::set<std::string> said;
   if (play != g_pplayer)
   {
      play = g_pplayer;
      said.clear();
   }
   if (said.insert(name).second)
   {
      const std::string msg = std::string(kind) + " " + name + " has no physics material: VPX defaults used (elasticity " + std::to_string(elasticity) + ", friction " + std::to_string(friction) + ")";
      PLOGW << msg;
      if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         g_pplayer->m_liveUI->PushNotification(msg, 10000);
   }
   return true;
}

// Ported at: VisualPinball.Unity/VisualPinball.Unity/VPT/Ball/BallCollider.cs

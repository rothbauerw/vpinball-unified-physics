// license:GPLv3+
// The host of a moving part of the contact system (contactparthost.h).

#include "core/stdafx.h"

#include "parts/pintable.h"
#include "core/player.h"

#include "physics/contactparthost.h"
#include "physics/contactsystem.h"
#include "physics/contactsurfacehost.h"
#include "physics/PhysicsEngine.h"
#include "physics/cabinet/NudgeHandler.h"

ContactPartHost::ContactPartHost(IEditable *editable, std::shared_ptr<ContactMovingPart> part, std::unique_ptr<PartAdapter> adapter, const RubberObjectSettings &settings,
                                 const std::filesystem::path &iniPath, const std::string &name, const char *kind, const float lo[3], const float hi[3])
   : ContactHost(editable, settings, iniPath, name, kind), m_part(std::move(part)), m_adapter(std::move(adapter))
{
   for (int i = 0; i < 3; i++)
   {
      m_lo[i] = lo[i];
      m_hi[i] = hi[i];
   }
}

RubberContact::V3 ContactPartHost::PartGravitySI()
{
   // the balls' ExternalVelocityIncrement (gravity, nudge) without the magnets, as an acceleration: per physics step in VPX units -> m/s^2
   if (g_pplayer == nullptr || g_pplayer->m_physics == nullptr || g_pplayer->m_pininput.m_nudgeHandler == nullptr)
      return RubberContact::V3(0.0, 0.0, -9.81);
   const Vertex3Ds g = g_pplayer->m_physics->GetGravity();
   const float slope = ANGTORAD(g_pplayer->m_ptable->GetPlayfieldSlope());
   const Vertex2D &ca = g_pplayer->m_pininput.m_nudgeHandler->GetCabinetAcceleration();
   Vertex3Ds dv = (float)PHYS_FACTOR * g;
   dv.x -= (float)PHYS_FACTOR * MS2TOVPUVPT2(ca.x);
   dv.y -= (float)PHYS_FACTOR * MS2TOVPUVPT2(ca.y) * cosf(slope);
   dv.z -= (float)PHYS_FACTOR * MS2TOVPUVPT2(ca.y) * sinf(slope);
   const double k = ContactSystem::kVelocityScale / PHYSICS_STEPTIME_S;
   return RubberContact::V3(dv.x * k, dv.y * k, dv.z * k);
}

// gravity + nudge once per contact cycle (ReadsDesign 6): PartAdvance runs after the cycle's Step, and both are constant within the cycle, so every part reads the one value of the
// cycle. The stock engine (no contact Step, no cycle count): each call computes it
static RubberContact::V3 PartGravityThisCycle()
{
   static uint64_t cycle = 0;
   static RubberContact::V3 g;
   const uint64_t now = ContactSystem::CycleNumber();
   if (now == 0 || now != cycle || !ContactSystem::Unified())
   {
      g = ContactPartHost::PartGravitySI();
      cycle = now;
   }
   return g;
}

void ContactPartHost::PartAdvance()
{
   const RubberContact::V3 g = PartGravityThisCycle();
   if (!m_gravityLogged)
   {
      m_gravityLogged = true;
      PLOGI << "Part " << m_name << ": gravity felt " << g.x << ' ' << g.y << ' ' << g.z << " m/s^2 (|g| " << g.Length() << ")";
   }
   m_part->SetGravity(g);   // (a nudge wakes a sleeping part)
   {
      // the contact system stepped it with its balls for steppedS; the rest of the cycle it moves alone
      const double rest = ContactSystem::CycleS() - m_part->steppedS;
      if (rest > 1e-9)
      {
         m_part->AdvanceAlone(rest);
         const GroupStep::Part *const gp = m_part->GroupPart();   // the energy reach: alone, no ball touches it: what its compliant stops hold (MovingPartState::squashJ)
         m_part->squashJ = gp != nullptr ? gp->StopSquashJ() : 0.0;
      }
      m_part->steppedS = 0.0;
      m_part->steppedThisCycle = false;
      m_part->NextCycleStart(ContactSystem::CycleS());   // (what starts at the next cycle's start: a jet's pending pulse)
   }
   m_adapter->Publish();
   // the part's events, in the order they happened: queued, the engine fires them after the free balls have moved (ContactSystem::Dispatch)
   std::vector<ContactMovingPart::Event> q;
   q.swap(m_part->events);
   if (q.empty())
      return;
   PartAdapter *const adapter = m_adapter.get();
   ContactSystem::DeferEvent([adapter, q]() { adapter->Fire(q); });
}

void ContactPartHost::Reload() const
{
   if (m_adapter->ReloadSettings() || m_ini.empty())
      return;   // (the part reloaded its own keys, or kept them; a host with no ini of its own has nothing to read)
   RubberObjectSettings s;
   if (m_hardSurface)
      LoadHardSurfaceSettings(s, m_ini, m_surfaceKind.c_str(), m_name, m_partE, m_partMu);
   else
      LoadSurfaceSettings(s, m_ini, m_surfaceKind.c_str(), m_name);
   m_set = s;
   PLOGI << "Rubber surface settings for " << m_name << " reloaded from " << m_ini.string() << ": rubber " << (s.contact ? 1 : 0) << ", alpha " << s.alphaSPerM << ", mu " << s.mu;
}

void ContactPartHost::Refresh(SurfaceContact &it, double, double, const RubberContact::V3 &) const
{
   // the part probes its own few wires and faces: no candidate list
   it.candR = -1.0;
   it.cand.clear();
   it.candV.clear();
}

RubberContact::TubeProbe ContactPartHost::Probe(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const
{
   if (it.partOut)   // (island reach: solved in another island or alone this cycle; the ball cannot reach it)
   {
      RubberContact::TubeProbe pr;
      pr.dist = INFINITY;
      pr.delta = -INFINITY;
      return pr;
   }
   m_part->SetBall(bs);
   return m_part->Probe(c);
}

RubberContact::TubeProbe ContactPartHost::ProbeNearest(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c) const
{
   if (it.partOut)   // (as Probe: the ball cannot reach it)
   {
      RubberContact::TubeProbe pr;
      pr.dist = INFINITY;
      pr.delta = -INFINITY;
      return pr;
   }
   // a part with shape tables (GroupHeldMesh: hinge sides, drop target, stand-up): the one nearest read over table pieces (CoreSurf::FeatureNearestProbe, the statics' and rubbers'),
   // each table in its own frame (GroupRestCentre: the centre where the part is now; GroupRestToWorld: the normal back), its own tree, the largest depth over its tables. A
   // translating mesh with no feature object (GroupSlideMesh, the triangle path): its triangle read (SlideMesh::Nearest) at its rest-frame centre. Else the part's own geometry
   // (ContactMovingPart::ProbeNearest). The radius passed, not set: the part's ball, which the solver's reads use, is left as it was
   double rho = 0.0;
   const bool tables = m_part->GroupHeldMesh(0, false, rho) != nullptr;
   const SlideMesh *const slide = tables ? nullptr : m_part->GroupSlideMesh();
   if (!tables && slide == nullptr)
      return m_part->ProbeNearest(c, bs.R, -1);
   RubberContact::TubeProbe pr;
   if (m_part->ProbeOff())   // (the one rule, as Probe: no surface)
   {
      pr.dist = INFINITY;
      pr.delta = -INFINITY;
      return pr;
   }
   if (slide != nullptr)
   {
      RubberContact::V3 cr;
      m_part->GroupRestCentre(0, c, nullptr, cr);
      GroupStep::Hit h;
      slide->Nearest(cr, bs.R, h);
      pr.seg = 0;
      pr.normal = h.n;
      pr.dist = bs.R - h.delta;
      pr.point = c - h.n * pr.dist;
      pr.rho = 0.0;
      pr.delta = h.delta;
      pr.overlap = h.delta > 0.0;
      pr.reff = h.reff;
      return pr;
   }
   double bestD = -INFINITY;
   RubberContact::V3 bestN;
   int surf = -1;
   for (int sf = 0; sf < m_part->GroupSurfaces(); sf++)
   {
      const CoreSurf::Object *const o = m_part->GroupHeldMesh(sf, false, rho);
      RubberContact::V3 cr;
      m_part->GroupRestCentre(sf, c, nullptr, cr);
      const RubberContact::TubeProbe nr = CoreSurf::FeatureNearestProbe(*o, bs, cr, rho, nullptr, RubberContact::V3(), 0.0);
      const double d = nr.seg >= 0 ? nr.delta : -INFINITY;   // (no piece within bs.R: none)
      if (surf < 0 || d > bestD)
      {
         bestD = d;
         bestN = m_part->GroupRestToWorld(sf, nr.normal);
         surf = sf;
      }
   }
   pr.seg = surf;
   pr.normal = bestN;
   pr.dist = bs.R - bestD;
   pr.point = c - bestN * pr.dist;
   pr.rho = 0.0;
   pr.delta = bestD;
   pr.overlap = bestD > 0.0;
   return pr;
}

void ContactPartHost::PushPieces(const RubberContact::BallSI &bs, const SurfaceContact &it, const RubberContact::V3 &c, std::vector<RubberContact::TubeProbe> &out) const
{
   out.clear();
   if (it.partOut || m_part->ProbeOff())   // (as Probe: the ball cannot reach it, or no surface)
      return;
   double rho = 0.0;
   const bool tables = m_part->GroupHeldMesh(0, false, rho) != nullptr;
   if (!tables && m_part->GroupSlideMesh() != nullptr)   // a translating mesh with no feature object: its triangle read, one row (ProbeNearest's)
   {
      out.push_back(ProbeNearest(bs, it, c));
      return;
   }
   thread_local std::vector<RubberContact::TubeProbe> side;
   for (int sf = 0; sf < m_part->GroupSurfaces(); sf++)
   {
      if (tables)   // each table's features' distances in its frame (GroupRestCentre: the centre where the part is now), each normal back to world (GroupRestToWorld)
      {
         const CoreSurf::Object *const o = m_part->GroupHeldMesh(sf, false, rho);
         RubberContact::V3 cr;
         m_part->GroupRestCentre(sf, c, nullptr, cr);
         CoreSurf::FeaturePieces(*o, bs, cr, nullptr, RubberContact::V3(), 0.0, side);
         for (RubberContact::TubeProbe pr : side)
         {
            pr.normal = m_part->GroupRestToWorld(sf, pr.normal);
            pr.point = c - pr.normal * pr.dist;
            pr.seg = sf;
            out.push_back(pr);
         }
         continue;
      }
      out.push_back(m_part->ProbeNearest(c, bs.R, sf));   // a part's own geometry: this surface's nearest point (its push-out read, ContactMovingPart::ProbeNearest)
   }
}

void ContactPartHost::VelocityAt(const RubberContact::TubeProbe &pr, RubberContact::V3 &v, RubberContact::V3 &w) const
{
   m_part->SurfaceVelocity(pr.point, v, w);
}


void ContactPartHost::CalcHitBBox()
{
   const float m = 1.0f;
   m_hitBBox = FRect3D(m_lo[0] - m, m_hi[0] + m, m_lo[1] - m, m_hi[1] + m, m_lo[2] - m, m_hi[2] + m);
   if (ContactTraceOn() && m_set.contact)
      PLOGI << "RubberGeom " << m_name << " " << m_surfaceKind << " x " << m_lo[0] << " " << m_hi[0] << " y " << m_lo[1] << " " << m_hi[1] << " z " << m_lo[2] << " " << m_hi[2];
}

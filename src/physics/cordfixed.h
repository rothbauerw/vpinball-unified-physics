// license:GPLv3+

// The fixed-height rubber band on the group step. The cord stays in the band's plane at its own height, no points of its own: its length is a closed form of the balls' positions and its
// stored energy one function of them. Bench: runs/2026-11-01-cord-fixed (design_two.md, the laws, what breaks), runs/2026-11-01-cord-100us (design_fixed.md, design_plate.md).
//
// V = sum over spans [ 1/2 (EA / l0) (L - l0)^2 + the squash at each body on a run ] + the grip springs.
// L = the taut length round the balls (tangents and arcs, in the band's plane) + what the runs gain bending round bodies.
// A body on a run is a contact force: at its station the run is behind it by a gap, shared between lifting the run and squashing the cord where the two forces balance; that sum is one function of the positions.
// A span's ends are notches: fixed points. A ball on a post or the plate is the group's own Item with the ring's law.

#pragma once
#include <algorithm>
#include <cmath>
#include <vector>
#include <memory>
#include <string>
#include "physics/groupstep.h"
#include "physics/hitsling.h"
#include "physics/bandpath.h"

namespace CordFixed
{
using GroupStep::Ball;
using GroupStep::V3;
using RubberContact::RubberParams;

// A body behind a span: at a cord's centre x, the signed clearance of the cord (radius r), and its gradient. Below zero: the cord is pressed in, however far (the free path is behind the body)
class CordBody
{
public:
   virtual ~CordBody() = default;
   virtual void Gap(const V3 &x, double r, double &g, V3 &m) const = 0;
};
// a round post behind a span, at the cord's height (band_stops); no top: its height isn't read from the table
class StopBody : public CordBody
{
public:
   V3 c0;
   double rCore = 0.0;
   void Gap(const V3 &x, const double r, double &g, V3 &m) const override
   {
      const double dx = x.x - c0.x, dy = x.y - c0.y, p = std::max(std::sqrt(dx * dx + dy * dy), 1e-12);
      m = V3(dx / p, dy / p, 0.0);
      g = p - rCore - r;
   }
};
struct Obstacle
{
   const CordBody *body = nullptr;   // null: an edge of the moving plate
   double x = 0.0;          // where along the span (m from A): a plate's edge, a stop post
   GroupStep::Item law;     // the shared squash law, cord on this body
   double bend = 0.0;       // how far this body holds the cord off its straight line at rest, signed along the span's yh (0: clear of it): part of the band's rest shape and stored energy, ball or no ball
};
struct Span
{
   V3 A, B, t, up = V3(0.0, 0.0, 1.0), yh;   // yh: across the span, in the band's plane
   double len = 0.0, l0 = 0.0, k = 0.0;
   std::vector<Obstacle> ob;
   bool bent = false;       // a body holds this span off its straight line at rest
   double bendMost = 0.0;
   double restV = 0.0, restT = 0.0, restLift = 0.0;   // with no ball: its stored energy and tension, set at load, and how far the cord's centre lifts at the first bend (the rest of the bend is squash)
   void Set(const V3 &a, const V3 &b, const double stretch, const double EA)
   {
      A = a;
      B = b;
      len = (B - A).Length();
      t = (B - A) * (1.0 / len);
      yh = up.Cross(t);
      l0 = len / (1.0 + stretch);
      k = EA / l0;
   }
};

// One side of a taut length: from an end (bx along the axis, dy off it, the ball's side) to where it leaves the ball. Value and slopes are C1 through s = 0: a closed form with no search
struct SideLen
{
   double s = 0.0, beta = 0.0, val = 0.0, Sb = 0.0, Sd = 0.0;
   void Set(const double bx, const double dy, const double R)
   {
      const double D2 = std::max(bx * bx + dy * dy, 1e-18), X = D2 - R * R;
      s = X > 0.0 ? std::sqrt(X) : 0.0;
      beta = std::atan2(R, s) - std::atan2(dy, bx);
      val = s + R * beta;
      Sb = (s * bx + R * dy) / D2;
      Sd = (s * dy - R * bx) / D2;
   }
};

// A ball on a span: its label and the grip's own state. The label changes only with the ball off the cord, where V does not read it
struct Touch
{
   bool on = false;     // touching at the state now
   V3 nh;               // the side the ball came from (+- yh)
   bool top = false;    // it came down onto the cord: the cord under it holds it up (the sphere's own circle); otherwise it came from the side, and the tension never lifts it
   double xiT = 0.0, xiB = 0.0, kT = 0.0, kB = 0.0;   // the grip: along the cord, and round it (the twist's spring)
};

// The plate's state (PartRecords; the touches are a kept list beside it). The cord is not in the engine's snapshot yet: the net's retake is its one user
struct CordState
{
   double phi = 0.0, omega = 0.0, iCoil = 0.0;   // iCoil: A
   bool pinned = false, atRest = false;   // no unknown: on a stop; atRest: the rest stop, otherwise the coil stop
   GroupStep::RestWatch plateRest;        // the rest rule's watch of the plate alone (the group restarts it where it adds the cord: contactsystem.cpp)
   bool plateIdle = false;
};

class Part final : public GroupStep::Part, public CordState
{
public:
   Part()
   {
      KeepState<CordState>(this);
      KeepVector(&tch);
   }
   static constexpr int kMaxEdges = 4;
   double EA = 126.7, rc = 0.5 * 6.35e-3, mu = 0.8, tanD = 0.15, refHz = 20.0;
   double w = 0.0, T0 = 37.4;   // bending length sqrt(EI / T0): rounds the line's axis
   std::vector<Span> span;
   bool grip = true;
   bool chain = true;   // two or more balls on one side of a span: one taut path round them all (design_two.md); false: each ball's length added, for the comparison
   // the plate: one body (plate and plunger through the rigid link), its spring and rest stop as stored energy, the coil's torque as a drive. Its values and laws: the sling's (hitsling.cpp, coilmodel.h, as bandcord.h)
   struct PlateDef
   {
      bool on = false;
      int span = 0;
      double x0 = 0.0, x1 = 0.0, sgn = 1.0;   // its edges on the span, and which way along yh it pushes
      double originN = 0.0, a = 0.0, h = 0.0, rest = 0.0;
      GroupStep::Item law;
   } pl;
   SlingSettings sl;
   FlipperDerived der;
   CoilSettings coilS;   // the plate's winding (sl.mech's power values), for the coil's one energy law
   CoilDerived coilD;
   SlingDriver driver;
   double minPhi = 0.0;                   // how far it ever went behind its seat (a rigid seat: never)
   mutable double phiQ = 0.0;   // the angle V is asked at
   mutable double dVdP = 0.0;   // d V / d phi from the last Solve with forces
   // what fires it: the cord dented this far at the ball (the real switch's gap), or a time. Reading it does no work
   double swGapM = 0.0, fireAtS = -1.0, tNow = 0.0;
   double maxPhi = 0.0, coilJ = 0.0;
   // the book, by what took it (diagnostics: nothing reads them)
   GroupStep::Item stretchLaw;   // the cord's stretch loss: only its Hunt-Crossley coefficient is set
   double bkStretch = 0.0, bkTwist = 0.0;
   bool twistLoss = true;   // the twist spring takes the rubber's tan_delta
   bool patchShear = true;  // the ball's patch in series with the grip, on the ring's sideways stiffness, friction limit and tan_delta
   GroupStep::Item patchLaw;
   double patchKH = 0.0, patchBeta = 0.0;
   double twistScale = 1.0;   // the twist spring against its calculated value
   double bkDash = 0.0, bkSquash = 0.0, bkGrip = 0.0, bkPivot = 0.0, bkRest = 0.0, bkStop = 0.0, bkTube = 0.0, bkCord = 0.0;
   void Loads(const double *q, const V3 &) override { gLoad = q[0]; }
   // diagnostics
   double maxT = 0.0;
   long nFar = 0;

   int nb = 0, ns = 0;
   std::vector<Touch> tch;

   void SetupPlate()
   {
      FlipperModel::Derive(sl.mech, der);
      coilS.vSupply = sl.mech.vSupply;
      coilS.rOhm = sl.mech.rP;
      coilS.lAirMH = sl.mech.lAirP;
      coilS.lArmMH = sl.mech.lArmP;
      coilS.bobbinMm = sl.mech.bobbinMm;
      coilS.x0 = sl.mech.x0P;
      CoilModel::Derive(coilS, coilD);
      driver.SetPulse(sl.pulseMs * 1e-3);
      // seated on its rest stop: metal or wood, far stiffer than anything the ball meets on the way (user 2026-11-01), and the motion during the contact doesn't matter: a hard stop with an impact law, no stiff spring (ModelStandards 3a)
      phi = 0.0;
      omega = iCoil = 0.0;
      pinned = atRest = true;
      phiQ = phi;
   }
   void Setup(const int balls)
   {
      nb = balls;
      ns = (int)span.size();
      const double r2 = rc * rc, EI = (EA / (kPi_ * r2)) * 0.25 * kPi_ * r2 * r2;
      w = std::sqrt(EI / T0);
      tch.assign((size_t)nb * ns, Touch());
      st.assign((size_t)nb * ns, Scr());
      V0S.assign(ns, 0.0);
      dLS.assign(ns, 0.0);
      TdS.assign(ns, 0.0);
      TmS.assign(ns, 0.0);
      gv.assign(nb, V3());
      farS.assign(ns, 0);
      L0S.assign(ns, 0.0);
   }
   // With the ball off the cord (or joining): which way it comes. V is zero before and after: the label can't alter it
   // Returns how far the ball's sphere is inside the cord there (0: clear): a ball first seen that deep is found inside (rule 8; no zero: reads piece 5). j: sp's index in span.
   // band_path: 0 here; the depth needs the other balls on the cord (InsideNow, read by FirstSight)
   double Label(const int j, const Span &sp, Touch &u, const Ball &b) const
   {
      (void)j;
      const V3 w0 = b.c - sp.A;
      phiQ = phi;
      const double aL = std::min(std::max(w0.Dot(sp.t), 0.0), sp.len);
      const double y = w0.Dot(sp.yh) - BaseY(sp, aL).y, dz = w0.Dot(sp.up), Rc = b.R + rc;
      u.nh = sp.yh * (y >= 0.0 ? 1.0 : -1.0);
      if (bandPath)   // (Part D4: no top label)
      {
         u.top = false;
         u.on = false;
         return 0.0;
      }
      u.top = dz > 0.0 && -b.v.Dot(sp.up) > std::fabs(b.v.Dot(sp.yh));
      u.on = false;
      Out o;
      Length(sp, u, b.c, b.R, false, o);
      // from the side above the plane the circle in the plane is smaller than Rc: it touches where the sphere does
      const double dPhys = !u.top && dz > 0.0 ? Rc - std::sqrt(std::max(Rc * Rc - dz * dz, 0.0)) : 0.0;
      return std::max(o.D - dPhys, 0.0);
   }
   // a ball seen for the first time (it joins, or it was off the cord): already inside is noted for the found-inside warning (rule 8): ball index, depth (m). The contact
   // system reads and clears it (contactsystem.cpp CordIsland)
   std::vector<std::pair<int, double>> found;
   // b: the cord's nb balls (band_path reads the ones on the cord; every touch must be in place before the first call of a pass, nowUsed cleared at the pass's start)
   void FirstSight(const int j, Touch &u, const Ball *b, const int i)
   {
      const double lab = Label(j, span[j], u, b[i]);
      const double in = bandPath ? InsideNow(j, b, i) : lab;
      if (in > 1e-6)
         found.emplace_back(i, in);
   }
   // a ball that joins: its side, and if it is found on the cord, nothing stored
   void Join(const Ball *b)
   {
      for (int i = 0; i < nb; i++)
         for (int j = 0; j < ns; j++)
            tch[(size_t)i * ns + j] = Touch();
      std::fill(nowUsed.begin(), nowUsed.end(), (char)0);
      for (int i = 0; i < nb; i++)
         for (int j = 0; j < ns; j++)
            FirstSight(j, tch[(size_t)i * ns + j], b, i);
   }

   // GroupStep::Part
   int NumDof() const override { return pl.on && !pinned ? 1 : 0; }
   int MaxDof() const override { return pl.on ? 1 : 0; }
   int NumCoords() const override { return pl.on ? 1 : 0; }
   int DofOf(int) const override { return NumDof() - 1; }
   GroupStep::CoordInfo Coord(int) const override
   {
      GroupStep::CoordInfo q;
      q.rate = omega;
      q.invM = 1.0 / Inertia(phi);
      q.reach = kArm;
      q.maxMove = 0.05;
      q.settle = 1e-9;
      q.invMFree = 1.0 / Inertia(phi);
      q.blockedSide = pinned ? (atRest ? -1 : 1) : 0;
      return q;
   }
   double Energy(const Ball *b, const int nBalls) const override
   {
      phiQ = phi;
      double e = pl.on ? PlateV(phi) + 0.5 * Inertia(phi) * omega * omega : 0.0;
      if (bandPath)
      {
         for (int j = 0; j < ns; j++)
         {
            POut P;
            e += PathAt(j, b, nBalls, nullptr, 0.0, phi, P, false) ? (nBalls == 0 ? nb0[j].E : Es(span[j], P.L)) : span[j].restV;   // (no ball: the saved no-ball energy)
            for (int i = 0; i < nBalls; i++)
            {
               const Touch &u = tch[(size_t)i * ns + j];
               e += 0.5 * u.kT * u.xiT * u.xiT + 0.5 * u.kB * u.xiB * u.xiB;
            }
         }
         return e;
      }
      thread_local std::vector<Out> oo;
      oo.resize(nBalls);
      for (int j = 0; j < ns; j++)
      {
         for (int i = 0; i < nBalls; i++)
         {
            Length(span[j], tch[(size_t)i * ns + j], b[i].c, b[i].R, false, oo[i]);
            const Touch &u = tch[(size_t)i * ns + j];
            e += 0.5 * u.kT * u.xiT * u.xiT + 0.5 * u.kB * u.xiB * u.xiB;
         }
         Chain(span[j], [&](const int i) -> Out & { return oo[i]; }, nBalls, false);
         double L, T;
         e += Solve(span[j], [&](const int i) -> const Out & { return oo[i]; }, nBalls, L, T, nullptr);
      }
      return e;
   }
   bool BeginStep(const Ball *b, const int, const double h, double *x, int off) override
   {
      b0 = b;
      phiQ = phi;
      if (pl.on)
      {
         gI0 = Inertia(phi);
         gp0 = gI0 * omega;
         gVolts = driver.Coil() ? coilS.vSupply : 0.0;
         gCoilLive = gVolts != 0.0 || iCoil != 0.0;
         gKin0 = FlipperModel::Kinematics(sl.mech, der, der.theta0 + phi);
         if (!pinned)
            x[off] = (omega + 0.5 * gAlpha * h) * h;
      }
      bool ok = true;
      for (int j = 0; j < ns; j++)
         if (farS[j])
            V0S[j] = span[j].restV;
         else
            ok = BeginSpan(b, j) && ok;
      return ok;
   }
   // The patch's shear, as Group::TakeLaw takes it: the law of a ball on a straight tube of the ring's rubber
   void SetPatchLaw(const RubberContact::RubberParams &rp)
   {
      const double E = rp.eMpa * 1e6, Estar = E / (1.0 - rp.nu * rp.nu), G = E / (2.0 * (1.0 + rp.nu)), Gstar = G / (2.0 - rp.nu);
      patchLaw.ktPerA = 8.0 * Gstar * rp.shearScale;
      patchLaw.hL = 2.0 * rc;
      patchKH = 4.0 / 3.0 * Estar;
      patchBeta = rp.betaLayer;
   }
   // Mindlin's stiffness at the patch this force makes: the shared law's depth at the force, its Kt there
   double PatchKt(const double N, const double R) const
   {
      if (N <= 0.0)
         return 0.0;
      GroupStep::Item L = patchLaw;
      const double R1 = 1.0 / (1.0 / R + 1.0 / rc);
      L.reff = std::sqrt(R1 * R);
      const double sr = std::sqrt(L.reff);
      L.kH = patchKH * sr;
      L.cL = L.hL > 0.0 ? L.kH * patchBeta * L.reff * sr : 0.0;
      return L.Kt(L.DepthOfForce(N));   // (the law's own inverse, contactlaw.h)
   }
   bool BeginSpan(const Ball *b, const int j)
   {
      const Span &sp = span[j];
      double L, T;
      if (bandPath)   // the path at the step's start: L0, V0, T and each ball's dent (StartPath)
      {
         if (!StartPath(b, j, T))
            return false;
      }
      else if (startReady && nb == 1)   // the step's rule has just worked this out at the same positions
      {
         V0S[j] = startV[j];
         T = startT[j];
      }
      else
      {
         if (!startReady)
            for (int i = 0; i < nb; i++)
               Length(sp, tch[(size_t)i * ns + j], b[i].c, b[i].R, true, st[(size_t)i * ns + j].o0);
         Chain(sp, [&](const int i) -> Out & { return st[(size_t)i * ns + j].o0; }, nb, true);
         V0S[j] = Solve(sp, [&](const int i) -> const Out & { return st[(size_t)i * ns + j].o0; }, nb, L, T, nullptr);
      }
      for (int i = 0; i < nb; i++)
      {
         Touch &u = tch[(size_t)i * ns + j];
         Scr &q = st[(size_t)i * ns + j];
         const Out &o = q.o0;
         // the grip's stiffness for this step (the shared Mindlin-Deresiewicz rule: one that rises holds the force, one that falls holds the stretch; what it stored only falls: heat)
         const double aw = std::max(o.a, w), bw = std::max(sp.len - o.a, w), l0a = sp.l0 * aw / sp.len, l0b = sp.l0 * bw / sp.len;
         double kT = EA * (1.0 / l0a + 1.0 / l0b), kB = kT / 6.0 * twistScale;
         if (patchShear)   // the ball's patch on the cord, in series with the cord's own stretch and twist: the shared law's shear, at the patch the pull makes
         {
            const double kP = PatchKt(T * o.Gfree, b[i].R);
            kT = kP > 0.0 ? kT * kP / (kT + kP) : 0.0;
            kB = kP > 0.0 && kB > 0.0 ? kB * kP / (kB + kP) : 0.0;
         }
         q.kT = kT;
         q.kB = kB;
         q.xiT = (kT > u.kT && u.kT > 0.0) ? u.xiT * u.kT / kT : u.xiT;
         q.xiB = (kB > u.kB && u.kB > 0.0) ? u.xiB * u.kB / kB : u.xiB;
         q.lossK = 0.5 * u.kT * u.xiT * u.xiT + 0.5 * u.kB * u.xiB * u.xiB - 0.5 * q.kT * q.xiT * q.xiT - 0.5 * q.kB * q.xiB * q.xiB;
         q.f = grip ? mu * T * o.Gfree : 0.0;
      }
      return true;
   }
   // A span no ball can touch this step: nothing to do but its constant V. Clear by more than a move the step can make (checked in Eval), not holding anything; the plate's span always counts as it carries the plate's own terms
   bool SpanFar(const Ball *b, const int j) const
   {
      if (pl.on && j == pl.span)
         return false;
      const Span &sp = span[j];
      for (int i = 0; i < nb; i++)
      {
         const Touch &u = tch[(size_t)i * ns + j];
         if (u.on || u.xiT != 0.0 || u.xiB != 0.0)
            return false;
         const V3 w0 = b[i].c - sp.A;
         const double aRaw = w0.Dot(sp.t), a = std::min(std::max(aRaw, 0.0), sp.len), over = aRaw - a, y = w0.Dot(sp.yh), lim = b[i].R + rc + kFarM + sp.bendMost;
         if (y * y + over * over <= lim * lim)
            return false;
      }
      return true;
   }
   bool Eval(const double *x, int off, const double h, V3 *F, V3 *M, double *Res, GroupStep::Jac J) override
   {
      const bool plDof = pl.on && !pinned;
      const double dphi = plDof ? x[off] : 0.0, phi1 = phi + dphi, phm = phi + 0.5 * dphi;
      double tauCord = 0.0;
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         if (farS[j])
         {
            bool still = true;
            for (int i = 0; i < nb && still; i++)
               still = x[6 * i] * x[6 * i] + x[6 * i + 1] * x[6 * i + 1] + x[6 * i + 2] * x[6 * i + 2] < kFarMove * kFarMove;
            if (still)
            {
               maxT = std::max(maxT, sp.restT);
               continue;
            }
            farS[j] = 0;
            if (!BeginSpan(b0, j))
               return false;
         }
         if (bandPath)
         {
            if (!EvalSpanPath(j, x, off, h, F, M, J, dphi, phi1, phm, plDof, tauCord))
               return false;
            continue;
         }
         double dn = 0.0, dLf = 0.0;
         for (int i = 0; i < nb; i++)
         {
            const Ball &bb = b0[i];
            const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]);
            const Touch &u = tch[(size_t)i * ns + j];
            Scr &q = st[(size_t)i * ns + j];
            phiQ = phi1;
            Length(sp, u, bb.c + dc, bb.R, false, q.o1);
            phiQ = phm;
            Length(sp, u, bb.c + dc * 0.5, bb.R, true, q.om);
         }
         Chain(sp, [&](const int i) -> Out & { return st[(size_t)i * ns + j].o1; }, nb, false);
         Chain(sp, [&](const int i) -> Out & { return st[(size_t)i * ns + j].om; }, nb, true);
         double gdSum = 0.0;
         for (int i = 0; i < nb; i++)
         {
            const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]);
            const Scr &q = st[(size_t)i * ns + j];
            dn += dc.Dot(dc);
            dLf += q.o1.L - q.o0.L;
            gdSum += q.om.G.Dot(dc) + q.om.LP * dphi;
         }
         dn += kArm * kArm * dphi * dphi;
         const double rsAll = dn > 1e-24 ? (dLf - gdSum) / dn : 0.0;   // the dashpot's path closed over the whole span, as V's
         double L1, T1, Lm, Tm;
         phiQ = phi1;
         const double V1 = Solve(sp, [&](const int i) -> const Out & { return st[(size_t)i * ns + j].o1; }, nb, L1, T1, nullptr);
         phiQ = phm;
         Solve(sp, [&](const int i) -> const Out & { return st[(size_t)i * ns + j].om; }, nb, Lm, Tm, gv.data());
         const double dVp = dVdP;
         TmS[j] = Tm;
         maxT = std::max(maxT, T1);
         // Gonzalez over the whole span: the mid-step force, closed along the move to the exact difference of V
         double mid = 0.0;
         for (int i = 0; i < nb; i++)
            mid += gv[i].Dot(V3(x[6 * i], x[6 * i + 1], x[6 * i + 2]));
         mid += dVp * dphi;
         // (a difference within the rounding of V and of the length it is made from is no difference: divided by the move, it would be a force that grows as the ball slows, in any step length)
         const double missV = (V1 - V0S[j]) - mid, roundV = std::numeric_limits<double>::epsilon() * (std::fabs(V1) + std::fabs(V0S[j]) + 2.0 * Tm * Lm);
         const double close = dn > 1e-24 && std::fabs(missV) > roundV ? missV / dn : 0.0;
         // the cord's own loss: a dashpot on the stretch rate (the shared law's form), along the free path
         const double eta = EA * tanD / (2.0 * kPi_ * refHz), Td = eta * dLf / (h * sp.l0);
         dLS[j] = dLf;
         TdS[j] = Td;
         tauCord -= dVp + kArm * kArm * dphi * close;
         for (int i = 0; i < nb; i++)
         {
            const Ball &bb = b0[i];
            const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]), dw(x[6 * i + 3], x[6 * i + 4], x[6 * i + 5]);
            Scr &q = st[(size_t)i * ns + j];
            const double dc2 = dc.Dot(dc);
            F[i] = F[i] - gv[i] - dc * close;
            const double dn1 = dc2 + kArm * kArm * dphi * dphi;
            const V3 Gd = q.om.G + dc * rsAll;
            const double GdP = q.om.LP + kArm * kArm * dphi * rsAll;
            F[i] = F[i] - Gd * Td;
            tauCord -= GdP * Td;
            // Hunt-Crossley on the stretch: the cord's pull on the ball grows with how fast the ball deepens its dent, by the shared law's coefficient (Item::DampC) with the pull in place of the squash's force, push-only. On the dent's exact difference, closed along the move as the dashpot's is, so it only takes energy out; V doesn't read it
            q.lossS = 0.0;
            const double feS = Tm * std::max(-q.om.Ld, 0.0);
            if (stretchLaw.alpha > 0.0 && feS > 0.0)
            {
               const double dD = q.o1.Deff - q.o0.Deff;
               const V3 gD = q.om.gR - q.om.gC;
               const double gP = -q.om.cenP, rsD = dn1 > 1e-24 ? (dD - gD.Dot(dc) - gP * dphi) / dn1 : 0.0, cD = stretchLaw.DampC(q.om.Deff, feS), fS = std::max(cD * dD / h, -feS);
               const V3 gDd = gD + dc * rsD;
               F[i] = F[i] - gDd * fS;
               tauCord -= (gP + kArm * kArm * dphi * rsD) * fS;
               q.lossS = fS * dD;
               if (J)
               {
                  const double gg[3] = { gD.x, gD.y, gD.z };
                  for (int a = 0; a < 3; a++)
                     for (int c = 0; c < 3; c++)
                        J[6 * i + a][6 * i + c] += cD * gg[a] * gg[c];
               }
            }
            // the grip
            // ([Contact] grip_in_step: its limit is mu times the pull the cord presses the ball with at mid-step, Tm Gfree, from this Eval's own unknowns, as a contact's mu N)
            if (gripInStep)
               q.f = grip ? mu * Tm * q.om.Gfree : 0.0;
            q.xiT1 = q.xiB1 = 0.0;
            q.lossTw = 0.0;
            double dfT = 0.0, dfB = 0.0;   // d fT / d f, d fB / d f: the grip's force's change with its limit (grip_in_step's slope)
            V3 tG, bG, RnG;                 // (the axes and lever the grip acted on, for that slope)
            if (q.f > 0.0 && (q.om.Deff > 0.0 || q.o1.Deff > 0.0))
            {
               const V3 &tt = sp.t;
               const V3 nm0 = q.o0.n + q.o1.n;
               const double nl = nm0.Length();
               const V3 nm = nl > 1e-9 ? nm0 * (1.0 / nl) : q.o1.n;
               const V3 bm = nm.Cross(tt);
               const V3 dth = (bb.w + dw * 0.5) * h;
               const V3 Rn = nm * bb.R;
               const double spT = dth.Cross(Rn).Dot(tt), spB = dth.Cross(Rn).Dot(bm);
               // the cord moves with the ball only across the span, in the plane; along it and up and down it stays
               const double St = dc.Dot(tt) + spT, upB = sp.up.Dot(bm), Sb = dc.Dot(sp.up) * upB + spB;
               double fT = 0.0, fB = 0.0;
               Chord(q.kT, q.f, q.xiT, St, fT, q.xiT1, q.pT0, q.pT1);
               Chord(q.kB, q.f, q.xiB, Sb, fB, q.xiB1, q.pB0, q.pB1);
               if (gripInStep && J)
               {
                  dfT = ChordDf(q.kT, q.f, q.xiT, St);
                  dfB = ChordDf(q.kB, q.f, q.xiB, Sb);
                  tG = tt;
                  bG = bm;
                  RnG = Rn;
               }
               // the rubber's own loss on the twist spring: tan_delta, the shared law's shear damper (tan_delta sqrt(k mt), spring and damper within the limit), on the step's own slip, so its work is the loss booked; none while it slides
               q.lossTw = 0.0;
               if (twistLoss)
               {
                  const double mt = 1.0 / (1.0 / bb.m + bb.R * bb.R / bb.I());
                  const auto Damp = [&](const double k, const double xi1, const double S, double &fc, double &dfc) {
                     if (k <= 0.0 || std::fabs(xi1) * k > q.f)
                        return;
                     const double tr = fc + ContactLaw::Law::Damper(tanD, k, mt) * S / h;
                     const double fD = std::min(std::max(tr, -q.f), q.f) - fc;
                     if (tr > q.f || tr < -q.f)   // (held at the limit: it moves with it)
                        dfc = tr > q.f ? 1.0 : -1.0;
                     fc += fD;
                     q.lossTw += fD * S;
                  };
                  Damp(q.kB, q.xiB1, Sb, fB, dfB);
                  if (patchShear)
                     Damp(q.kT, q.xiT1, St, fT, dfT);
               }
               const V3 Fs = (tt * fT + bm * fB) * -1.0;
               F[i] = F[i] - tt * fT - sp.up * (upB * fB);
               M[i] = M[i] + Rn.Cross(Fs);
            }
            else
            {
               q.pT0 = q.pT1 = q.pB0 = q.pB1 = 0.0;
            }
            if (J)
            {
               // Newton's slope: the cord is soft beside 2 m / h^2, so the outer product and the string's own pull are enough
               const double ga[3] = { q.om.G.x, q.om.G.y, q.om.G.z }, tv[3] = { sp.t.x, sp.t.y, sp.t.z };
               const double aw = std::max(q.om.a, w), bw = std::max(sp.len - q.om.a, w), kg = q.om.Deff > 0.0 && !q.om.shadow ? Tm * (1.0 / aw + 1.0 / bw) : 0.0;
               for (int a = 0; a < 3; a++)
                  for (int c = 0; c < 3; c++)
                     J[6 * i + a][6 * i + c] += 0.5 * h * kg * ((a == c ? 1.0 : 0.0) - tv[a] * tv[c]);
               for (int k = 0; k < nb; k++)
               {
                  const Out &ok = st[(size_t)k * ns + j].om;
                  const double gb[3] = { ok.G.x, ok.G.y, ok.G.z };
                  for (int a = 0; a < 3; a++)
                     for (int c = 0; c < 3; c++)
                        J[6 * i + a][6 * k + c] += 0.5 * h * sp.k * ga[a] * gb[c];
               }
               // grip_in_step: the grip's force moves with its limit f = mu Tm Gfree, through the tension (dTm / d dc_k = 0.5 k G_k, the span's own term above; Gfree's turning held
               // fixed as G's is): on the ball's force rows -(t dfT + up upB dfB) df and its spin rows Rn x -(t dfT + b dfB) df
               if (gripInStep && (dfT != 0.0 || dfB != 0.0) && Tm > 0.0)
               {
                  const double upB = sp.up.Dot(bG);
                  const V3 dFd = tG * dfT + sp.up * (upB * dfB), dMd = RnG.Cross(tG * dfT + bG * dfB);
                  const double fr[6] = { dFd.x, dFd.y, dFd.z, dMd.x, dMd.y, dMd.z };
                  const double cf = mu * q.om.Gfree * 0.5 * sp.k;
                  for (int k = 0; k < nb; k++)
                  {
                     const Out &ok = st[(size_t)k * ns + j].om;
                     const double gb[3] = { ok.G.x, ok.G.y, ok.G.z };
                     for (int a = 0; a < 6; a++)
                        for (int c = 0; c < 3; c++)
                           J[6 * i + a][6 * k + c] += h * fr[a] * cf * gb[c];
                  }
               }
            }
         }
      }
      phiQ = phi;
      gPlateLoss = gCoilW = 0.0;
      double tauC = 0.0;
      if (pl.on)
      {
         gOver = gCoilLive ? CoilOver(dphi, h) : CoilModel::OverMove{};
         tauC = gCoilLive ? CoilTorque(gOver, dphi) : 0.0;
      }
      if (pl.on && !plDof)
         gTauPinned = -PlateVp(phi) + tauC + tauCord;
      if (plDof)
      {
         // the plate's own row: its momentum, its spring and rest stop as exact differences, its losses on the mid-step rate, the coil's torque a drive (as bandcord.h)
         const GroupStep::MeanInertia mi(gI0, Inertia(phi1), gp0, dphi, h);   // (the shared inertia row: the plate's inertia varies with its angle)
         double dTdphi;
         if (std::fabs(dphi) > 1e-7)
            dTdphi = mi.KineticSlope((1.0 / mi.I1 - 1.0 / gI0) / dphi);
         else
         {
            const double e = 1e-6;
            dTdphi = mi.KineticSlope((1.0 / Inertia(phm + e) - 1.0 / Inertia(phm - e)) / (2.0 * e));
         }
         const double Vp = std::fabs(dphi) > 1e-7 ? (PlateV(phi1) - PlateV(phi)) / dphi : PlateVp(phm);
         double tauS, cR;
         RestStop(phm, tauS, cR);
         const double om = dphi / h, tauD = tauS > 0.0 ? std::max(-cR * om, -tauS) : 0.0;
         const double bd = sl.mech.bDamping;
         const double Fl = -Vp + tauD - bd * om + tauC - dTdphi + tauCord;
         gPlateLoss = -(tauD - bd * om) * dphi;
         gRestL = -tauD * dphi;
         gPivotL = bd * om * dphi;
         gCordTau = tauCord;
         gCoilW = tauC * dphi;
         Res[off] = mi.Row() - h * Fl;
         if (J)
         {
            // (the coil's term by differences of the same closed form: the magnet's pull, a negative stiffness, and the closing speed's back EMF)
            const double e = 1e-9 + 1e-6 * std::fabs(dphi);
            const double dTau = gCoilLive ? (CoilTorque(CoilOver(dphi + e, h), dphi + e) - CoilTorque(CoilOver(dphi - e, h), dphi - e)) / (2.0 * e) : 0.0;
            J[off][off] += mi.Slope(h) + 0.5 * h * std::max(PlateVpp(phm), 0.0) + bd + cR - h * dTau;
         }
      }
      return true;
   }
   // stops: bit 0 the plate's coil stop, bit 1 its rest
   double StopExcess(const double *x, int off, unsigned mask = ~0u) const override
   {
      if (!pl.on || pinned)
         return -INFINITY;
      double e = -INFINITY;
      if (mask & 1u)
         e = std::max(e, phi + x[off] - PhiStop());
      if (mask & 2u)
         e = std::max(e, -(phi + x[off]));
      return e;
   }
   // touch_predict piece 3 (design 3.2a): the same stops at the step's start (bit 0 the coil stop, bit 1 the rest) on phi, the plate's inertia with the plunger's. No stiffness
   // of their own: the ASSUMED steel stop (AssumedStopK) at the plunger's lever sets d only (the rest stop's contact point is not modelled: the same lever, ASSUMED)
   int StopsNow(const double *acc, GroupStep::StopNow *out, int max) const override
   {
      if (!pl.on || pinned || max < 2)
         return 0;
      int n = 0;
      const double a0 = acc != nullptr ? acc[0] : 0.0, I = Inertia(phi);
      const double k = GroupStep::AssumedStopK(FlipperModel::Kinematics(sl.mech, der, der.theta0 + phi).lever * 1e-3);
      const auto add = [&](const double gap, const double v, const double a, const int side, const unsigned id) {
         if (!(gap > 0.0))
            return;
         GroupStep::StopNow &o = out[n++];
         o.gap = gap, o.v = v, o.a = a, o.vs = 0.0, o.m = I, o.k = k, o.coord = 0, o.side = side, o.id = id;
      };
      add(PhiStop() - phi, omega, a0, 1, 1u);
      add(phi, -omega, -a0, -1, 2u);
      return n;
   }
   unsigned CrossingStops(const double *x, int off) const override
   {
      return (StopExcess(x, off, 1u) > 0.0 ? 1u : 0u) | (StopExcess(x, off, 2u) > 0.0 ? 2u : 0u);
   }
   // Stop rule 2 (dead), runs/2026-11-22-touch-predict/design.md 3.2d: pinned at an arrival; within d at the start (touch_predict: stopNear > 0) on the stop whatever
   // its start rate
   bool PinOnStop(const double *, int) override
   {
      const bool low = phi < 0.5 * PhiStop();
      if (pinned || (!(stopNear > 0.0) && (low ? omega > 0.0 : omega < 0.0)))
         return false;
      pinned = true;
      atRest = low;
      gPinJ += 0.5 * Inertia(phi) * omega * omega;   // the plunger stops on the steel coil stop: inelastic
      omega = 0.0;
      return true;
   }
   // off the rest stop: the step's own forces take it off, the coil's or the cord's against the ball's reaction
   bool FreedByStep() override
   {
      if (!pl.on || !pinned || !atRest || gFreed || gTauPinned + gLoad <= 0.0)
         return false;
      pinned = atRest = false;
      gFreed = true;
      return true;
   }
   double KineticJ() const override { return pl.on ? 0.5 * Inertia(phi) * omega * omega : 0.0; }
   void ScaleSpeeds(double f) override { omega *= f; }
   // the limit from the middle of the step ([Contact] grip_in_step 0 only: with 1 each Eval works it out itself and the group does not call this)
   double UpdateGrip(const double *, double h) override
   {
      if (!grip)
         return 0.0;
      double ch = 0.0;
      for (int j = 0; j < ns; j++)
         for (int i = 0; i < nb && !farS[j]; i++)
         {
            Scr &q = st[(size_t)i * ns + j];
            const double f = mu * TmS[j] * q.om.Gfree;
            ch = std::max(ch, std::fabs(f - q.f) * h / b0[i].m);
            q.f = f;
         }
      return ch;
   }
   void StepFacts(const Ball *b, const int, const GroupStep::Settings &, GroupStep::StepFactList &f) override
   {
      if (pl.on)
      {
         phiQ = phi;
         double yl, dy;
         Limit(phi, yl, dy);
         if (!pinned)
         {
            f.Stiffness(std::sqrt(std::max(PlateVpp(phi), 0.0) / Inertia(phi)), false, 103);
            f.Field(w, std::fabs(omega) * dy, 0.0, 104);   // the plate moves the cord by no more than a share of its bending length
         }
         if (driver.Coil() || iCoil > 1e-6 * coilD.iss)
         {
            const FlipperSettings &s = sl.mech;
            const FlipperModel::Kin k = FlipperModel::Kinematics(s, der, der.theta0 + phi);
            const double frac = (k.x - der.xMin) / s.bobbinMm;
            f.TimeConstant((der.aP + der.bP / (frac + s.x0P)) * 1e-3 / s.rP, 105);
         }
      }
      startV.resize(ns);
      startT.resize(ns);
      if (bandPath)
      {
         StepFactsPath(b, f);
         return;
      }
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         for (int i = 0; i < nb; i++)
            Length(sp, tch[(size_t)i * ns + j], b[i].c, b[i].R, true, st[(size_t)i * ns + j].o0);
         double L, T;
         startV[j] = Solve(sp, [&](const int i) -> const Out & { return st[(size_t)i * ns + j].o0; }, nb, L, T, nullptr);
         startT[j] = T;
         for (int i = 0; i < nb; i++)
         {
            const Out &o = st[(size_t)i * ns + j].o0;
            const double aw = std::max(o.a, w), bw = std::max(sp.len - o.a, w);
            double kTens = sp.k * o.G.Dot(o.G) + T * (1.0 / aw + 1.0 / bw);
            for (int e = 0; e < o.nEd; e++)
               kTens += T / std::max(o.ed[e].a1, w);   // a run bent round a body: its pull rate
            const double omega = std::sqrt(kTens / b[i].m);
            if (o.Deff > 0.0)
            {
               f.Stiffness(omega, false, 100);
            }
            else
            {
               const double rate = -o.ohat.Dot(b[i].v);
               if (rate > 1e-6 && o.gap < 0.05)
                  f.Approach(std::max(o.gap, 0.0), rate, omega, 102, [&] { return -o.ohat.Dot(f.BallF(i)) / b[i].m; });   // (touch_predict: the ball's closing acceleration from its net force now, fNet)
            }
         }
      }
      startReady = true;
   }
   void Accept(const double *x, int off, double h, bool onStop, double &driveJ, double &lossJ, bool &) override
   {
      if (pl.on)
      {
         lossJ += gPinJ;
         bkStop += gPinJ;
         gPinJ = 0.0;
         if (!pinned)
         {
            const double dq = x[off], phi1 = phi + dq;
            const GroupStep::MeanInertia mi(gI0, Inertia(phi1), gp0, dq, h);
            const double I1 = mi.I1;
            double om1 = mi.EndRate();
            gAlpha = (om1 - omega) / h;
            if (onStop)
            {
               lossJ += 0.5 * I1 * om1 * om1;
               bkStop += 0.5 * I1 * om1 * om1;
               om1 = 0.0;
               pinned = true;
               atRest = phi1 < 0.5 * PhiStop();
            }
            phi = phi1;
            omega = om1;
            maxPhi = std::max(maxPhi, phi);
            minPhi = std::min(minPhi, phi);
            driveJ += gCoilW;
            coilJ += gCoilW;
            lossJ += gPlateLoss;
            bkRest += gRestL;
            bkPivot += gPivotL;
            bkTube += gLoad * dq;
            bkCord += gCordTau * dq;
         }
         iCoil = gOver.i1;
         gFreed = false;
         driver.Tick(h);
         tNow += h;
         phiQ = phi;
      }
      for (int j = 0; j < ns; j++)
      {
         if (farS[j])
            continue;
         lossJ += TdS[j] * dLS[j];
         bkDash += TdS[j] * dLS[j];
         for (int i = 0; i < nb; i++)
         {
            Touch &u = tch[(size_t)i * ns + j];
            Scr &q = st[(size_t)i * ns + j];
            // what the step's limit cut at the start, what stays beyond it at the end, and what the stiffness rule let go: all only falls
            lossJ += q.lossS + q.lossTw;
            bkStretch += q.lossS;
            bkTwist += q.lossTw;
            lossJ += q.lossK;
            const double lossBefore = lossJ;
            const auto Close = [&](const double k, const double f, const double xiStart, const double p0, const double p1, const double xi1, double &keep) {
               if (k <= 0.0 || f <= 0.0)
               {
                  keep = 0.0;
                  return 0.5 * k * xiStart * xiStart;
               }
               const double lim = f / k;
               keep = std::min(std::max(xi1, -lim), lim);
               const double cut = 0.5 * k * xiStart * xiStart - p0;
               return cut + p1 - 0.5 * k * keep * keep;
            };
            double keepT = 0.0, keepB = 0.0;
            const bool active = q.f > 0.0 && (bandPath ? q.om.in || q.o1.in : q.om.Deff > 0.0 || q.o1.Deff > 0.0);   // (band_path: its circle in the path)
            if (active)
            {
               lossJ += Close(q.kT, q.f, q.xiT, q.pT0, q.pT1, q.xiT1, keepT);
               lossJ += Close(q.kB, q.f, q.xiB, q.pB0, q.pB1, q.xiB1, keepB);
               if (bandPath ? !q.o1.in : q.o1.Deff <= 0.0)   // off the cord at the step's end: what it held goes as heat
               {
                  lossJ += 0.5 * q.kT * keepT * keepT + 0.5 * q.kB * keepB * keepB;
                  keepT = keepB = 0.0;
               }
            }
            else
               lossJ += 0.5 * q.kT * q.xiT * q.xiT + 0.5 * q.kB * q.xiB * q.xiB;
            bkGrip += lossJ - lossBefore + q.lossK;
            u.kT = q.kT;
            u.kB = q.kB;
            u.xiT = keepT;
            u.xiB = keepB;
         }
      }
   }
   void AfterStep(const GroupStep::Group &g) override
   {
      phiQ = phi;
      // what each ball keeps on each post, stop and the plate between the cycles (a group is built afresh each cycle)
      for (int k = 0; k < g.ni; k++)
      {
         const GroupStep::Item &it = g.item[k];
         if (it.b >= 0 || it.s < postFirst || it.s >= postFirst + nShapes)
            continue;
         Keep &kp = keep[(size_t)it.a * nShapes + (it.s - postFirst)];
         kp.touching = it.touching;
         kp.xi = it.xi;
         kp.sm = it.sm;
         kp.ra = it.ra;
         kp.lasting = it.lasting;
         if (pl.on && it.s == postFirst + nShapes - 1)
            GroupStep::pieceStats.cordTubeSkip += it.gapSkip;   // (the plate tube's step-start reads skipped by its kept bound)
      }
      for (int i = 0; i < nb; i++)
      {
         lastC[i] = g.ball[i].c;
         lastR[i] = g.ball[i].R;
      }
      if (pl.on)
      {
         if (fireAtS >= 0.0 && tNow >= fireAtS)
         {
            driver.Trigger();
            fireAtS = -1.0;
         }
         if (pinned && !atRest && bandPath)
         {
            POut P;
            GroupStep::pieceStats.cordPath[3]++;
            if (PathAt(pl.span, &g.ball[0], nb, nullptr, 0.0, phi, P, true))   // (with H: the end read the next start takes, as below)
            {
               const Span &sp = span[pl.span];
               dVdP = std::max(sp.k * (P.L - sp.l0), 0.0) * P.g[P.nv - 1];
               if (-dVdP - PlateVp(phi) + CoilTorqueAt(phi) < 0.0)
                  pinned = false;
            }
         }
         else if (pinned && !atRest)
         {
            // off the coil stop once the torque on it points away
            thread_local std::vector<Out> oo;
            thread_local std::vector<V3> gg;
            oo.resize(nb);
            gg.resize(nb);
            const Span &sp = span[pl.span];
            for (int i = 0; i < nb; i++)
               Length(sp, tch[(size_t)i * ns + pl.span], g.ball[i].c, g.ball[i].R, true, oo[i]);
            Chain(sp, [&](const int i) -> Out & { return oo[i]; }, nb, true);
            double L, T;
            Solve(sp, [&](const int i) -> const Out & { return oo[i]; }, nb, L, T, gg.data());
            if (-dVdP - PlateVp(phi) + CoilTorqueAt(phi) < 0.0)
               pinned = false;
         }
      }
      startReady = false;
      for (int j = 0; j < ns; j++)
         farS[j] = SpanFar(&g.ball[0], j) ? 1 : 0;
      if (bandPath)   // on the band: the ball's circle in the span's path at the step's end (the sides read first: past an end, the actual one)
      {
         for (int j = 0; j < ns; j++)
         {
            if (farS[j])
               continue;
            const Span &sp = span[j];
            for (int i = 0; i < nb; i++)
            {
               Touch &u = tch[(size_t)i * ns + j];
               const V3 w0 = g.ball[i].c - sp.A;
               const double aRaw = w0.Dot(sp.t);
               if (u.on && (aRaw < 0.0 || aRaw > sp.len))
                  u.nh = sp.yh * (w0.Dot(sp.yh) - BaseY(sp, std::min(std::max(aRaw, 0.0), sp.len)).y >= 0.0 ? 1.0 : -1.0);
            }
            POut P;
            GroupStep::pieceStats.cordPath[3]++;
            const bool ok = PathAt(j, &g.ball[0], nb, nullptr, 0.0, phi, P, true);   // (with H: the read the next step's start takes, StepFactsPath, by the memo)
            for (int i = 0; i < nb; i++)
            {
               Touch &u = tch[(size_t)i * ns + j];
               u.on = ok && P.in[i];
               if (!u.on)
                  Label(j, sp, u, g.ball[i]);
            }
         }
         return;
      }
      for (int i = 0; i < nb; i++)
         for (int j = 0; j < ns; j++)
         {
            if (farS[j])
               continue;
            Touch &u = tch[(size_t)i * ns + j];
            if (u.on && !u.top)
            {
               // behind an end the energy is even in y: the side is the ball's actual one, so it steps back in front with no jump
               const Span &sp = span[j];
               const V3 w0 = g.ball[i].c - sp.A;
               const double aRaw = w0.Dot(sp.t);
               if (aRaw < 0.0 || aRaw > sp.len)
                  u.nh = sp.yh * (w0.Dot(sp.yh) - BaseY(sp, std::min(std::max(aRaw, 0.0), sp.len)).y >= 0.0 ? 1.0 : -1.0);
            }
            Out o;
            Length(span[j], u, g.ball[i].c, g.ball[i].R, false, o);
            u.on = o.Deff > 0.0;
            if (o.pastLine)
               nFar++;
            if (!u.on)
               Label(j, span[j], u, g.ball[i]);
         }
   }
   void AfterRestore() override { phiQ = phi; }
   // ---- what the engine's cord path asks of a band (cordband.h, contactsystem.cpp, contactsurfacehost.cpp) ----
   struct Circle { double x = 0.0, y = 0.0, r = 0.0; bool twin = false; };   // r: the cord centre's radius round it
   struct SwitchSpec { double x = 0.0, y = 0.0, bx = 0.0, by = 0.0; bool coil = false; };
   static constexpr int kMaxSwitches = 8;
   struct Geo
   {
      bool hasPlate = false;
      int nSwitches = 0;
      SwitchSpec sw[kMaxSwitches];
   } geo;
   std::vector<Circle> circles;   // posts and stops, the Items a ball meets at the cord's height
   double zc = 0.0;               // the cord's height, world
   RubberParams ringRp;           // the table's rubber: the ring's law
   double switchGapM = 0.0;
   long energySteps = 0;          // counted by the contact system: none expected
   void AttachGroup(const Ball *b, const int n)
   {
      Setup(n);
      keep.assign((size_t)n * nShapes, Keep());
      lastC.assign(n, V3());
      lastR.assign(n, 0.0);
      for (int i = 0; i < n; i++)
      {
         lastC[i] = b[i].c;
         lastR[i] = b[i].R;
      }
      if (n > 0)
         Join(b);
   }
   void RemapBalls(const int *oldOfNew, const int n, const Ball *b)
   {
      const std::vector<Touch> oldT = tch;
      const std::vector<Keep> oldK = keep;
      const int ob = nb;
      Setup(n);
      keep.assign((size_t)n * nShapes, Keep());
      lastC.assign(n, V3());
      lastR.assign(n, 0.0);
      for (int i = 0; i < n; i++)
      {
         lastC[i] = b[i].c;
         lastR[i] = b[i].R;
         const int o = oldOfNew[i];
         for (int j = 0; j < ns && o >= 0 && o < ob; j++)
            tch[(size_t)i * ns + j] = oldT[(size_t)o * ns + j];
         for (int s = 0; s < nShapes && o >= 0 && o < ob; s++)
            keep[(size_t)i * nShapes + s] = oldK[(size_t)o * nShapes + s];
      }
      std::fill(nowUsed.begin(), nowUsed.end(), (char)0);
      for (int i = 0; i < n; i++)   // the new balls, with every touch in place
         if (!(oldOfNew[i] >= 0 && oldOfNew[i] < ob))
            for (int j = 0; j < ns; j++)
               FirstSight(j, tch[(size_t)i * ns + j], b, i);
   }
   // the start of a cycle with its balls: what was worked out for the last cycle's end isn't kept; a ball off the cord may have moved since, its side and zero are read again (V doesn't read them)
   void BeginGroupCycle(const Ball *b)
   {
      startReady = false;
      phiQ = phi;
      for (int j = 0; j < ns; j++)
         farS[j] = 0;
      for (int i = 0; i < nb; i++)
      {
         lastC[i] = b[i].c;
         lastR[i] = b[i].R;
      }
      std::fill(nowUsed.begin(), nowUsed.end(), (char)0);
      for (int i = 0; i < nb; i++)
         for (int j = 0; j < ns; j++)
         {
            Touch &u = tch[(size_t)i * ns + j];
            if (!u.on)
               FirstSight(j, u, b, i);
         }
   }
   class PostShape : public GroupStep::Shape
   {
   public:
      const Part *pt = nullptr;
      int j = 0;
      void Probe(const V3 &c, const double R, GroupStep::Hit &h, bool /*startPressed*/) const override
      {
         const Circle &q = pt->circles[j];
         h.off = q.twin;   // (every read says whether it is off)
         if (q.twin)
         {
            h.delta = -1.0;   // (a twin is never met: the far test's infinite gap)
            h.n = V3(0.0, 0.0, 1.0);
            h.reff = R;
            h.curvDist = 0.0;
            return;
         }
         const double dx = c.x - q.x, dy = c.y - q.y, D = std::sqrt(dx * dx + dy * dy), aa = D - q.r, zz = c.z - pt->zc, dist = std::sqrt(aa * aa + zz * zz);
         const double ex = D > 0.0 ? dx / D : 1.0, ey = D > 0.0 ? dy / D : 0.0, na = dist > 0.0 ? aa / dist : 1.0, nz = dist > 0.0 ? zz / dist : 0.0;
         h.delta = R + pt->rc - dist;
         h.n = V3(ex * na, ey * na, nz);
         const double R1 = 1.0 / (1.0 / R + 1.0 / pt->rc), kLong = RubberContact::TubeAlongCurvature(1.0 / q.r, pt->rc, na);   // the effective radius as ProbeTube (na: the normal's outward in-plane cosine, ProbeTube's -(n . dn))
         h.reff = std::sqrt(R1 / std::max(1.0 / R + kLong, 0.05 / R));
         h.curvDist = D;
      }
   };
   // Into the group, after AddPart, before its Configure
   template <class Tube> void AddPostShapes(GroupStep::Group &g, Tube &tube)
   {
      postFirst = g.ns;
      postShape.resize(circles.size());
      for (size_t k = 0; k < circles.size(); k++)
      {
         PostShape &q = postShape[k];
         q.pt = this;
         q.j = (int)k;
         q.rp = ringRp;
         q.layerM = 2.0 * rc;
         g.AddShape(&q);
      }
      if (pl.on)
      {
         tube.pt = this;
         tube.rp = ringRp;
         tube.layerM = 2.0 * rc;
         tube.part = g.np - 1;
         g.AddShape(&tube);
      }
   }
   // After its Configure: what each ball kept on each
   void RestorePostItems(GroupStep::Group &g)
   {
      for (int k = 0; k < g.ni; k++)
      {
         const GroupStep::Item &it = g.item[k];
         if (it.b >= 0 || it.s < postFirst || it.s >= postFirst + nShapes)
            continue;
         const Keep &kp = keep[(size_t)it.a * nShapes + (it.s - postFirst)];
         g.SetShapeItem(k, kp.xi, kp.ra, nullptr, nullptr, kp.touching ? &kp.sm : nullptr);
         g.item[k].lasting = g.item[k].touching && kp.touching && kp.lasting;   // (lasting_rule: kept with the stretch)
      }
   }
   bool OnCord(const int i) const
   {
      for (int j = 0; j < ns; j++)
         if (tch[(size_t)i * ns + j].on)
            return true;
      return false;
   }
   // how fast a ball came on, by the span it is on: the script's Hit
   double ClosingOnCord(const int i, const V3 &v) const
   {
      phiQ = phi;
      double best = 0.0;
      for (int j = 0; j < ns; j++)
      {
         Out o;
         const Touch &u = tch[(size_t)i * ns + j];
         if (u.on)
         {
            Length(span[j], u, lastC[i], lastR[i], false, o);
            best = std::max(best, -o.ohat.Dot(v));
         }
      }
      return best;
   }
   // how far a ball is from the cord and from anything of its own it touches: it stays in the group until clear
   double CordGap(const int i) const
   {
      if (i < 0 || i >= nb)
         return 1.0;
      phiQ = phi;
      double gap = 1e30;
      for (int j = 0; j < ns; j++)
      {
         Out o;
         const Touch &u = tch[(size_t)i * ns + j];
         if (bandPath)
         {
            Dent d;
            DentFill(span[j], u, lastC[i], lastR[i], phi, d);
            gap = std::min(gap, u.on ? 0.0 : -d.Deff);
            continue;
         }
         Length(span[j], u, lastC[i], lastR[i], false, o);
         gap = std::min(gap, u.on ? 0.0 : o.gap);
      }
      for (size_t k = 0; k < circles.size(); k++)
      {
         GroupStep::Hit hp;
         postShape.empty() ? (void)0 : postShape[k].Probe(lastC[i], lastR[i], hp, false);
         if (!postShape.empty())
            gap = std::min(gap, keep[(size_t)i * nShapes + k].touching ? 0.0 : -hp.delta);
      }
      return gap;
   }
   // (paper_P7.md 2) how far a ball (centre c, radius R) is from where this cord can be in the coming cycle, on the cord's own geometry: each span's cord as BaseY places it now
   // (its stops' bends and the plate at its angle now, at the ball's own station, the law's), with radius rc, less that span's move D_j (the straight rest line missed a held
   // sling's bend: runs/2026-11-30-sling-return/design_take.md); each post's cord circle (PostShape's distance; a twin is never met), less the largest
   // move of the spans that end on it; and the plate's face where it is now (PlateTube's segment), less plateMove. D_j, per span (the span's ends are fixed on their posts, so a push
   // moves only its own span): the deepest deflection now on that span by its held balls (dNow[j]) plus the largest move of what can push that span in the cycle, the held balls whose
   // travel reaches it (push[j], SpanPush) and, on the plate's span, plateMove. A span with no ball and no plate on it: D_j 0. Empty dNow / push: no held ball. Read before the cord's
   // first step too (its post shapes and plate tube are made there): the same formulas. m
   double QueryGap(const V3 &c, const double R, const std::vector<double> &dNow, const std::vector<double> &push, const double plateMove) const
   {
      double gap = 1e30;
      const auto D = [&](const int j) { return (j < (int)dNow.size() ? dNow[j] : 0.0) + std::max(j < (int)push.size() ? push[j] : 0.0, geo.hasPlate && pl.on && j == pl.span ? plateMove : 0.0); };
      phiQ = phi;
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         double pd = 0.0;
         if (bandPath && PathDist(j, c, R, phi, pd))   // band_path: the span's path with no ball on it, at the plate's angle now (no BaseY line)
         {
            gap = std::min(gap, pd - rc - R - D(j));
            continue;
         }
         if (bandPath)   // no path: nothing bounds the cord there (a fault, counted)
         {
            gap = std::min(gap, -1.0);
            continue;
         }
         const double u = std::min(std::max((c - sp.A).Dot(sp.t), 0.0), sp.len);
         gap = std::min(gap, (c - (sp.A + sp.t * u + sp.yh * BaseY(sp, u).y)).Length() - rc - R - D(j));
      }
      for (const Circle &q : circles)
         if (!q.twin)
         {
            double move = -1.0, all = 0.0;   // the spans that end on this post (their end within 1 mm of its cord circle); none found: every span's (a bound)
            for (int j = 0; j < ns; j++)
            {
               const double dj = D(j);
               all = std::max(all, dj);
               if (std::fabs(std::hypot(span[j].A.x - q.x, span[j].A.y - q.y) - q.r) < 1e-3 || std::fabs(std::hypot(span[j].B.x - q.x, span[j].B.y - q.y) - q.r) < 1e-3)
                  move = std::max(move, dj);
            }
            const double dx = c.x - q.x, dy = c.y - q.y, aa = std::sqrt(dx * dx + dy * dy) - q.r, zz = c.z - zc;
            gap = std::min(gap, std::sqrt(aa * aa + zz * zz) - rc - R - (move < 0.0 ? all : move));
         }
      if (geo.hasPlate && pl.on)
      {
         const Span &sp = span[pl.span];
         double yl = 0.0, dyl = 0.0;
         Limit(phi, yl, dyl);
         if (bandPath)   // the cord on the plate: the stadium round its corners (PlateTube)
         {
            double dz, aa, Din;
            V3 ein;
            bool corner;
            PlateStadium(c, phi, dz, aa, Din, ein, corner);
            return std::min(gap, std::sqrt(aa * aa + dz * dz) - rc - R - plateMove);
         }
         const V3 p0 = sp.A + sp.t * pl.x0 + sp.yh * (pl.sgn * yl), dp = sp.t * (pl.x1 - pl.x0);
         const double ll = dp.Dot(dp), u = ll > 0.0 ? std::min(std::max((c - p0).Dot(dp) / ll, 0.0), 1.0) : 0.0;
         gap = std::min(gap, (c - (p0 + dp * u)).Length() - rc - R - plateMove);
      }
      return gap;
   }
   // a ball (centre c, radius R, travel reach this cycle) this cord holds, per span: how far past the span's rest line it holds it now (its centre within R + rc
   // of the line: dNow[j]) and, when its travel reaches the span (gap to the rest line <= reach), its travel as a push on that span (push[j]). The caller clears both per cord. m
   void SpanPush(const V3 &c, const double R, const double reach, std::vector<double> &dNow, std::vector<double> &push) const
   {
      dNow.resize((size_t)ns, 0.0);
      push.resize((size_t)ns, 0.0);
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         const double u = std::min(std::max((c - sp.A).Dot(sp.t), 0.0), sp.len), g = (c - (sp.A + sp.t * u)).Length() - rc - R;
         dNow[j] = std::max(dNow[j], -g);
         if (g <= std::max(reach, 0.0))
            push[j] = std::max(push[j], std::max(reach, 0.0));
      }
   }
   // the most the plate face can carry the cord in the coming cycle T, by the energy reach (design_reach.md section 1, as the bat's EnergyMove): nothing while it
   // is quiet (PlateQuiet: at rest, no coil, no pulse pending) and its coil cannot start within T (CoilWorkBound 0); otherwise its turn is at most what all its energy as speed makes in
   // T, sqrt(w0^2 + 2 E / I) T with E its spring's stored energy now (PlateV) plus its coil's work bound (CoilWorkBound) and I its smallest inertia over the stroke (rest, now, stop),
   // the turn clamped at its rest (phi 0) and its coil stop (the stops are hard); the face move is the larger change of the face (Limit) over that range. m
   double PlateMoveM(const double T) const
   {
      if (!geo.hasPlate || !pl.on || (PlateQuiet() && CoilWorkBound(T) <= 0.0))
         return 0.0;
      const double inertia = std::max(std::min({ Inertia(0.0), Inertia(phi), Inertia(PhiStop()) }), 1e-12);
      const double E = std::max(PlateV(phi), 0.0) + CoilWorkBound(T);
      const double dphi = DriveCappedReach(std::fabs(omega), 0.0, inertia, std::numeric_limits<double>::infinity(), E, T);   // (no feed: E is its drives' bound; no drive
                                                                                                                               // acceleration bound known: the cap alone decides)
      const double lo = std::max(std::min(phi - dphi, phi), 0.0), hi = std::min(std::max(phi + dphi, phi), std::max(PhiStop(), phi));
      double y = 0.0, yl = 0.0, yh = 0.0, dy = 0.0;
      Limit(phi, y, dy);
      Limit(lo, yl, dy);
      Limit(hi, yh, dy);
      return std::max({ yh - y, y - yl, 0.0 });
   }
   bool PlateQuiet() const { return !geo.hasPlate || (plateIdle && !driver.Coil() && driver.pending <= 0.0); }   // the one rest rule (PlateRestStep), and no drive since: only whether to step it alone
   // the plate at its rest angle (phi 0) and still, with no drive since: what the cord's reach, its release and its drawing read (asleep is not at rest: it can sleep on its coil stop)
   bool PlateAtRest() const
   {
      if (!geo.hasPlate)
         return true;
      double y = 0.0, dy = 0.0;
      Limit(phi, y, dy);
      return !driver.Coil() && driver.pending <= 0.0 && GroupStep::RestWatch::Still(std::fabs(phi) * std::fabs(dy), std::fabs(omega) * std::fabs(dy));
   }
   // the plate's watch after a share dt alone (GroupStep::RestWatch): its one rest pose, the angle (it moves the cord by dy per radian, Limit) and the coil's current (full scale: its
   // steady current with the coil held on); driven while its coil or a trigger is on
   void PlateRestStep(const double dt)
   {
      if (!geo.hasPlate)
         return;
      double y = 0.0, dy = 0.0;
      Limit(phi, y, dy);
      plateIdle = plateRest.Step(GroupStep::RestWatch::Pose().Add(phi, std::fabs(dy)).State(iCoil, coilD.iss), std::fabs(omega) * std::fabs(dy), driver.Coil() || driver.pending > 0.0, false, dt);
   }
   // the cord's displacement at a switch blade, from the deepest ball's own runs (a blade reads where the cord is: nothing here acts on the ball)
   double SwitchPush(const int s) const
   {
      const SwitchSpec &sw = geo.sw[s];
      phiQ = phi;
      double best = 0.0;
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         const V3 w0 = V3(sw.x, sw.y, sp.A.z) - sp.A;
         const double x = w0.Dot(sp.t);
         if (x < 0.0 || x > sp.len || std::fabs(w0.Dot(sp.yh)) > 1e-2)
            continue;
         const double blade = std::fabs(sp.yh.x * sw.bx + sp.yh.y * sw.by);
         for (int i = 0; i < nb; i++)
         {
            Out o;
            Length(sp, tch[(size_t)i * ns + j], lastC[i], lastR[i], false, o);
            if (o.Deff <= 0.0)
               continue;
            const double dx = x - o.a, right = dx >= 0.0 ? 1.0 : -1.0, bx = dx >= 0.0 ? sp.len - o.a : o.a;
            SideLen S;
            S.Set(bx, o.dt, o.Rr);
            const double sb = std::sin(S.beta), cb = std::cos(S.beta);
            double depth;
            if (std::fabs(dx) <= o.Rr * sb)
               depth = std::sqrt(std::max(o.Rr * o.Rr - dx * dx, 0.0)) - o.dt;   // under the ball's arc
            else
               depth = cb > 1e-6 ? (dx >= 0.0 ? sp.len - x : x) * sb / cb : 0.0;   // on its straight run, down to the post
            (void)right;
            best = std::max(best, depth * blade);
         }
      }
      return best;
   }
   bool SwitchIsClosed(const int s) const { return swClosed[s] != 0; }
   void CycleBegin()
   {
      bool any = false;
      for (int s = 0; s < geo.nSwitches; s++)
      {
         const bool closed = SwitchPush(s) >= switchGapM;
         swClosed[s] = closed ? 1 : 0;
         any = any || (closed && geo.sw[s].coil);
      }
      (void)any;
      if (pl.on && swGapM > 0.0)
      {
         bool sw = false;
         for (int i = 0; i < nb; i++)
         {
            if (bandPath)
            {
               Dent d;
               DentFill(span[pl.span], tch[(size_t)i * ns + pl.span], lastC[i], lastR[i], phi, d);
               sw = sw || d.Deff >= swGapM;
               continue;
            }
            Out o;
            Length(span[pl.span], tch[(size_t)i * ns + pl.span], lastC[i], lastR[i], false, o);
            sw = sw || o.Deff >= swGapM;
         }
         driver.Update(sw);
      }
   }
   // ---- the drawn band (requirement 11): the cord's path across its span, post, tangent, round the balls, tangent, post, read once a frame. No state, nothing the step reads ----
   struct DrawV { double x, y, r, thOut; };
   struct DrawSide { std::vector<DrawV> v; };   // from the first notch to the last, ends with radius 0
   mutable std::vector<DrawSide> drawS;         // two a span: the balls pressing from each side
   bool DrawActive() const
   {
      if (!PlateAtRest())
         return true;
      for (const Span &sp : span)
         if (sp.bent)
            return true;
      for (const Touch &u : tch)
         if (u.on)
            return true;
      return false;
   }
   void DrawPrepare() const
   {
      phiQ = phi;
      drawS.resize((size_t)ns * 2);
      thread_local std::vector<Out> oo;
      oo.resize(nb);
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         for (int i = 0; i < nb; i++)
            Length(sp, tch[(size_t)i * ns + j], lastC[i], lastR[i], false, oo[i]);
         Chain(sp, [&](const int i) -> Out & { return oo[i]; }, nb, false);
         for (int side = 0; side < 2; side++)
         {
            std::vector<DrawV> &v = drawS[(size_t)j * 2 + side].v;
            v.clear();
            const double sg = side == 0 ? 1.0 : -1.0;
            v.push_back({ 0.0, 0.0, 0.0, 0.0 });
            for (int i = 0; i < nb; i++)
               if (oo[i].Deff > 0.0 && !oo[i].shadow && oo[i].sg == sg)
                  v.push_back({ oo[i].a, oo[i].dt, oo[i].Rr, 0.0 });
            std::sort(v.begin() + 1, v.end(), [](const DrawV &p, const DrawV &q) { return p.x < q.x; });
            v.push_back({ sp.len, 0.0, 0.0, 0.0 });
            for (size_t k = 0; k + 1 < v.size(); k++)
            {
               const double dx = v[k + 1].x - v[k].x, dy = v[k + 1].y - v[k].y, dr = v[k + 1].r - v[k].r, X = dx * dx + dy * dy - dr * dr, s = X > 0.0 ? std::sqrt(X) : 0.0;
               v[k].thOut = std::atan2(dy, dx) - std::atan2(dr, s);
            }
         }
      }
   }
   // how far the cord is off its straight line at a station, across the span, in the span's own +yh
   double DrawY(const int j, const double x) const
   {
      const Span &sp = span[j];
      double y = BaseY(sp, std::min(std::max(x, 0.0), sp.len)).y;
      for (int side = 0; side < 2; side++)
      {
         const std::vector<DrawV> &v = drawS[(size_t)j * 2 + side].v;
         if (v.size() <= 2)
            continue;
         double here = 0.0;
         bool found = false;
         for (size_t k = 0; k + 1 < v.size() && !found; k++)
         {
            // the straight run from this one to the next, between where it leaves one and meets the other
            const DrawV &p = v[k], &q = v[k + 1];
            const double sn = std::sin(p.thOut), cs = std::cos(p.thOut), xa = p.x + p.r * sn, ya = p.y - p.r * cs, xb = q.x + q.r * sn, yb = q.y - q.r * cs;
            if (x >= xa && x <= xb && xb > xa)
            {
               here = ya + (yb - ya) * (x - xa) / (xb - xa);
               found = true;
            }
         }
         for (size_t k = 1; k + 1 < v.size() && !found; k++)   // or on a ball's arc
            if (std::fabs(x - v[k].x) <= v[k].r)
            {
               here = v[k].y - std::sqrt(v[k].r * v[k].r - (x - v[k].x) * (x - v[k].x));
               found = true;
            }
         y += (side == 0 ? 1.0 : -1.0) * std::min(here, 0.0);
      }
      return y;
   }
   // a ring of the drawn mesh with its centre at (x, y), m: where it goes and how it turns. False: on no span
   bool DrawAt(const double x, const double y, double &sx, double &sy, double &cosA, double &sinA) const
   {
      int best = -1;
      double bestD = 5e-3, st = 0.0;
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         const double wx = x - sp.A.x, wy = y - sp.A.y, a = wx * sp.t.x + wy * sp.t.y, d = std::fabs(wx * sp.yh.x + wy * sp.yh.y);
         if (a > 0.0 && a < sp.len && d < bestD)
         {
            best = j;
            bestD = d;
            st = a;
         }
      }
      if (best < 0)
         return false;
      const Span &sp = span[best];
      const double Y = DrawY(best, st), e = 1e-3, slope = (DrawY(best, st + e) - DrawY(best, st - e)) / (2.0 * e), turn = std::atan(slope) * (sp.t.x * sp.yh.y - sp.t.y * sp.yh.x >= 0.0 ? 1.0 : -1.0);
      if (std::fabs(Y) < 1e-6 && std::fabs(slope) < 1e-5)
         return false;
      sx = sp.yh.x * Y;
      sy = sp.yh.y * Y;
      cosA = std::cos(turn);
      sinA = std::sin(turn);
      return true;
   }
   // At load, after the spans, their bodies and the plate: a span's rest with no ball. Nothing here is worked out again while no ball is near
   void SetupRest()
   {
      phiQ = phi;
      SetupPath();
      for (Span &sp : span)
      {
         double L;
         sp.restV = Solve(sp, [](const int) -> const Out & { static const Out none; return none; }, 0, L, sp.restT, nullptr);
         if (bandPath)   // the path with no ball: round the stop posts and the plate's corners
         {
            POut P;
            const int j = (int)(&sp - &span[0]);
            if (PathAt(j, nullptr, 0, nullptr, 0.0, phi, P, false))
            {
               sp.restV = Es(sp, P.L);
               sp.restT = std::max(sp.k * (P.L - sp.l0), 0.0);
            }
         }
         for (const Obstacle &ob : sp.ob)
            if (ob.bend != 0.0 && sp.restLift == 0.0)
            {
               Edge e;
               e.law = &ob.law;
               e.gr = std::fabs(ob.bend);
               e.a1 = ob.x;
               e.a2 = sp.len - ob.x;
               sp.restLift = Share(e, sp.restT);
            }
      }
   }
   void SetNShapes()
   {
      nShapes = (int)circles.size() + (pl.on ? 1 : 0);
      swClosed.assign(kMaxSwitches, 0);
   }
   int postFirst = 0, nShapes = 0;
   struct Keep { bool touching = false; V3 xi; RubberContact::RollAngle ra; bool lasting = false; RubberContact::SlipMem sm; /* sm: friction_edge's record, kept with the stretch */ };
   std::vector<Keep> keep;
   std::vector<PostShape> postShape;
   std::vector<V3> lastC;
   std::vector<double> lastR;
   std::vector<char> swClosed;
   std::vector<std::shared_ptr<StopBody>> stopBodies;   // what the obstacles point at
   // The engine's snapshot (contactsystem.cpp SaveStart, band_path; BandDesign B4): what a later cycle reads beyond the part's records (CordState, tch). The ball count the touches are
   // sized by; each ball's memory on each post and the plate (keep: the ring Items', put back by RestorePostItems); where each ball was at the last step's end (lastC, lastR: the band
   // query and the switches read them before the next cycle's start); the switches (swClosed: the host reads them while the sling is off); the spans clear of every ball (farS: a
   // step of the cord alone starts from the last step's); the coil's driver and the plate's clock (tNow, fireAtS); the plate's last acceleration (gAlpha: the next step's first guess)
   struct Kept
   {
      int nb = 0;
      std::vector<Keep> keep;
      std::vector<V3> lastC;
      std::vector<double> lastR;
      std::vector<char> swClosed, farS;
      SlingDriver driver;
      double tNow = 0.0, fireAtS = -1.0, gAlpha = 0.0;
      std::vector<bandpd::Kept> kp;   // band_path: each span's kept path (BandDesign D7 REVISED 2026-12-06)
   };
   void SaveKept(Kept &k) const
   {
      k.nb = nb;
      k.keep = keep;
      k.lastC = lastC;
      k.lastR = lastR;
      k.swClosed = swClosed;
      k.farS = farS;
      k.driver = driver;
      k.tNow = tNow;
      k.fireAtS = fireAtS;
      k.gAlpha = gAlpha;
      k.kp = kp;
   }
   // after RestoreRecords (the touches put back at their saved size); AfterRestore then remakes phiQ
   void RestoreKept(const Kept &k)
   {
      if (k.nb != nb)   // the step's work sized by the ball count (Setup), its contents remade by the next step
      {
         st.assign((size_t)k.nb * ns, Scr());
         gv.assign(k.nb, V3());
      }
      nb = k.nb;
      keep = k.keep;
      lastC = k.lastC;
      lastR = k.lastR;
      swClosed = k.swClosed;
      farS = k.farS;
      driver = k.driver;
      tNow = k.tNow;
      fireAtS = k.fireAtS;
      gAlpha = k.gAlpha;
      kp = k.kp;
   }
   // the plate's laws
   double PhiStop() const { return sl.mech.stopDeg * FlipperModel::DEG; }
   // the energy reach, the coil law (runs/2026-11-14-reach-p1b/brief_coil.md items 2-3): the most work the sling's coil can do on the plate in the coming cycle T. Its driver
   // reads the switches once per cycle and starts a pulse after its delay, so the coil is on in the cycle only if it is on now, its pending pulse starts within T, or (armed, its delay
   // shorter than T) a switch can start it now. The current cannot jump: i <= min(i0 + V / L T, V / R), L its smallest (the plunger at rest, farthest out); the force at that current
   // with the plunger closed (the largest gap factor); the work at most that force over the plunger's whole remaining stroke (it cannot pass its stop)
   double CoilWorkBound(const double T) const
   {
      if (!pl.on)
         return 0.0;
      const bool on = driver.Coil() || (driver.pending > 0.0 && driver.pending < T) || (driver.armed && driver.pending <= 0.0 && sl.coilDelayMs * 1e-3 < T);
      const double V = on ? coilS.vSupply : 0.0;
      const FlipperSettings &s = sl.mech;
      const FlipperModel::Kin k = FlipperModel::Kinematics(s, der, der.theta0 + phi);
      const double lMin = (coilD.a + coilD.b / (std::max((der.xRest - der.xMin) / coilS.bobbinMm, 0.0) + coilS.x0)) * 1e-3;
      const double iMax = std::min(std::fabs(iCoil) + V / std::max(lMin, 1e-9) * T, std::max(V / coilS.rOhm, std::fabs(iCoil)));
      return CoilModel::Force(coilS, coilD, 0.0, iMax) * std::max(k.x - der.xMin, 0.0) * 1e-3;
   }
   double Inertia(const double ph) const
   {
      const FlipperModel::Kin k = FlipperModel::Kinematics(sl.mech, der, der.theta0 + ph);
      return der.iFlipper + sl.mech.plungerKg * (k.lever * 1e-3) * (k.lever * 1e-3);
   }
   double PlateV(const double ph) const
   {
      const FlipperSettings &s = sl.mech;
      const double u = der.xRest - FlipperModel::SliderX(s, der, der.theta0 + ph);
      return 1e-3 * (s.preloadN * u + 0.5 * der.kSpringNPerMm * u * u);
   }
   double PlateVp(const double ph) const { const double e = 1e-7; return (PlateV(ph + e) - PlateV(ph - e)) / (2.0 * e); }
   double PlateVpp(const double ph) const { const double e = 1e-5; return (PlateV(ph + e) - 2.0 * PlateV(ph) + PlateV(ph - e)) / (e * e); }
   void RestStop(const double ph, double &tauS, double &cD) const
   {
      (void)ph;
      tauS = cD = 0.0;   // the rest stop is the hard seat
   }
   // The coil's torque on the plate at the current now, N m
   double CoilTorqueAt(const double ph) const
   {
      const FlipperModel::Kin k = FlipperModel::Kinematics(sl.mech, der, der.theta0 + ph);
      return CoilModel::Force(coilS, coilD, (k.x - der.xMin) / coilS.bobbinMm, iCoil) * k.lever * 1e-3;
   }
   // The circuit and the force over a trial move of the plate: the plunger's move through the link, from the step's start, so a retake is identical (CoilModel::Over, the coil's only energy law)
   CoilModel::OverMove CoilOver(const double dphi, const double h) const
   {
      const double x1 = FlipperModel::SliderX(sl.mech, der, der.theta0 + phi + dphi);
      return CoilModel::Over(coilS, coilD, (gKin0.x - der.xMin) / coilS.bobbinMm, (x1 - der.xMin) / coilS.bobbinMm, (gKin0.x - x1) * 1e-3, gVolts, iCoil, h);
   }
   // The plunger's force as a torque on the plate over the same move: F dx / dphi, the link's chord, so the plate is given exactly the plunger's work. No move: the lever there
   double CoilTorque(const CoilModel::OverMove &o, const double dphi) const
   {
      if (std::fabs(dphi) > 1e-7)
         return o.force * (gKin0.x - FlipperModel::SliderX(sl.mech, der, der.theta0 + phi + dphi)) * 1e-3 / dphi;
      return o.force * FlipperModel::LeverMm(sl.mech, der, der.theta0 + phi + 0.5 * dphi) * 1e-3;
   }
   double RestPhi() const
   {
      double lo = -0.2, hi = 0.0;
      for (int it = 0; it < 40; it++)
      {
         const double mid = 0.5 * (lo + hi);
         (PlateVp(mid) > 0.0 ? hi : lo) = mid;
      }
      return 0.5 * (lo + hi);
   }
   // where the cord's centre must be clear of the plate's face at the cord's height, along the push, from the rest line; and its rate with the angle
   void Limit(const double ph, double &y, double &dy) const
   {
      const double t = ph + pl.rest, ct = std::cos(t), st = std::sin(t);
      y = pl.originN + pl.a / ct + pl.h * st / ct + rc / ct;
      dy = (pl.a * st + pl.h) / (ct * ct) + rc * st / (ct * ct);
   }
   // the plate's lift at angle ph: how far the cord on its face stands off the rest line along the push (up * Limit's y), the one translation the plate tube moves by. Its
   // reads (PlateTube::Probe, PlateStadium) measure the ball centre less it, and so does its kept frame (PlateTube::KeptFrame); dy: Limit's rate, if asked
   V3 PlateLift(const double ph, double *const dy = nullptr) const
   {
      double yl, d;
      Limit(ph, yl, d);
      if (dy != nullptr)
         *dy = d;
      return span[pl.span].yh * pl.sgn * yl;
   }
   // The cord as the plate has bent it, with no ball: straight to the plate's edges from the posts, flat along its face. A function of the span's station and the plate's angle only, so no state and no choice. It follows the face with a bend rounded by the bending length, about the depth the cord sinks into the plate
   struct Base { double y = 0.0, ya = 0.0, yp = 0.0; };
   Base BaseY(const Span &sp, const double a) const
   {
      Base b;
      if (sp.bent)
         for (const Obstacle &ob : sp.ob)
            if (ob.bend != 0.0)   // straight from each post to the body, the same rounding as the plate's edges
            {
               const double p = a / ob.x, q = (sp.len - a) / (sp.len - ob.x), e1 = w / ob.x, e2 = w / (sp.len - ob.x);
               const double r1 = std::sqrt((p - 1.0) * (p - 1.0) + e1 * e1), s1 = 0.5 * (p + 1.0 - r1), ds1 = 0.5 * (1.0 - (p - 1.0) / r1) / ob.x;
               const double r2 = std::sqrt((s1 - q) * (s1 - q) + e2 * e2), s2 = 0.5 * (s1 + q - r2), dq = -1.0 / (sp.len - ob.x);
               b.y += ob.bend * s2;
               b.ya += ob.bend * 0.5 * (ds1 + dq - (s1 - q) * (ds1 - dq) / r2);
            }
      if (!pl.on || &sp != &span[pl.span])
         return b;
      double yl, dy;
      Limit(phiQ, yl, dy);
      if (yl <= 0.0)
         return b;
      const double yr = yl < w ? yl * yl / (2.0 * w) : yl - 0.5 * w, dyr = yl < w ? yl / w : 1.0;
      const double p = a / pl.x0, q = (sp.len - a) / (sp.len - pl.x1), e1 = w / pl.x0, e2 = w / (sp.len - pl.x1);
      // the least of p, 1, q, smoothly
      const double r1 = std::sqrt((p - 1.0) * (p - 1.0) + e1 * e1), s1 = 0.5 * (p + 1.0 - r1), ds1 = 0.5 * (1.0 - (p - 1.0) / r1) / pl.x0;
      const double r2 = std::sqrt((s1 - q) * (s1 - q) + e2 * e2), s2 = 0.5 * (s1 + q - r2);
      const double dq = -1.0 / (sp.len - pl.x1), ds2 = 0.5 * (ds1 + dq - (s1 - q) * (ds1 - dq) / r2);
      b.y += pl.sgn * yr * s2;
      b.ya += pl.sgn * yr * ds2;
      b.yp = pl.sgn * dyr * dy * s2;
      return b;
   }

   // A run blocked by a body: what it shares between lift and squash
   struct Edge
   {
      const GroupStep::Item *law = nullptr;
      double gr = 0.0, g = 0.0, ell = 0.0, a1 = 0.0, a2 = 0.0;   // the gap to share; the full gap; how far the run has left the ball there; the run's lengths either side of the body
      V3 dgr, da1;
      double dgrP = 0.0, da1P = 0.0;   // their rates with the plate's angle
      double x = 0.0;
      mutable double xLast = -1.0;   // this Solve's last root: the next tension's Newton starts here (Solve clears it, so nothing is kept between calls)
   };
   // One ball on one span
   struct Out
   {
      double L = 0.0, D = 0.0, Deff = 0.0, a = 0.0, qLen = 0.0, gap = 0.0, Rc = 0.0, Gfree = 0.0;
      bool pastLine = false;
      bool in = false;   // band_path: the ball's circle is in the span's path (FillOut)
      V3 G, n, ohat;
      // what the squash needs: the same wrap at a smaller radius
      double La = 0.0, Ld = 0.0, LR = 0.0, sg = 1.0;   // the free length's slopes along the span, across it, with the circle's radius; which side the ball presses from
      bool shadow = false;   // the taut path round the other balls is clear of this one: no force, whatever its own dent
      double Rr = 0.0, dt = 0.0, gradA = 0.0, cenP = 0.0, LP = 0.0;   // cenP: how the ball's offset from the cord moves with the plate's angle; LP: how the free length does
      V3 gC, gR;
      mutable double sq = 0.0;   // the squash Solve found
      int nEd = 0;
      Edge ed[kMaxEdges];
   };
   // The free length of one ball on one span, and the bodies its runs are blocked by. Everything is in the plane: a = along, y = across, dz = off the plane
   void Length(const Span &sp, const Touch &u, const V3 &c, const double R, const bool wantG, Out &o) const
   {
      const double Rc = R + rc;
      const V3 w0 = c - sp.A;
      const double aRaw = w0.Dot(sp.t), a = std::min(std::max(aRaw, 0.0), sp.len), over = aRaw - a, dz = w0.Dot(sp.up);
      const Base bs = BaseY(sp, a);
      const double y = w0.Dot(sp.yh) - bs.y;   // measured from the cord as the plate has it: a ball touching it stores nothing, wherever the plate is
      const bool inA = aRaw > 0.0 && aRaw < sp.len;
      o.cenP = o.LP = 0.0;
      const double sgn = u.on ? u.nh.Dot(sp.yh) : (y >= 0.0 ? 1.0 : -1.0);
      o.a = a;
      o.Rc = Rc;
      o.L = sp.len;
      o.nEd = 0;
      o.pastLine = false;
      o.La = o.Ld = o.LR = 0.0;
      o.sg = sgn >= 0.0 ? 1.0 : -1.0;
      o.shadow = false;
      o.ohat = sp.yh * (y >= 0.0 ? 1.0 : -1.0);
      // the circle the ball cuts in the plane. From the side: below the plane the sphere's own, which presses the ball down; above it, no smaller: the tension never lifts the ball. Coming down: above the plane the sphere's own, which holds it up
      const double Rs2 = std::max(Rc * Rc - dz * dz, 1e-12), Rs = std::sqrt(Rs2);
      const bool sph = u.top ? dz >= 0.0 : dz < 0.0;
      const double Rr = sph ? Rs : Rc, Rp = sph ? -dz / Rs : 0.0;
      const V3 gR = sp.up * Rp;
      // where its centre is across the line: from the side, signed by its side, so past the line the length keeps growing; coming down, the line rounded by the bending length, either side
      double cen;
      V3 gC;
      if (u.top)
      {
         const double e1 = std::sqrt(Rc * Rc + w * w) - Rc, r = std::sqrt(y * y + over * over + w * w);
         cen = r - e1;
         gC = (sp.yh * y + sp.t * over + sp.t * (inA ? -y * bs.ya : 0.0)) * (1.0 / r);
         o.cenP = -y * bs.yp / r;
      }
      else
      {
         const double ys = sgn * y;
         if (over == 0.0)
         {
            cen = ys;
            gC = sp.yh * sgn + sp.t * (inA ? -sgn * bs.ya : 0.0);
            o.cenP = -sgn * bs.yp;
         }
         else
         {
            // behind the span's end the nearest cord point is the end, on the post: the distance to it, either side (as from above), so nothing jumps where y changes sign
            const double yy = std::sqrt(y * y + over * over);
            cen = yy;
            gC = (sp.yh * y + sp.t * over) * (1.0 / std::max(yy, 1e-12));
         }
         o.pastLine = u.on && ys < 0.0 && over == 0.0;
      }
      o.D = Rr - cen;
      o.Deff = o.D;
      o.gap = -o.Deff;
      // the cord's place from the ball's centre
      // behind an end the cord lies toward the end point, the way the distance is taken
      const double yo = std::sqrt(y * y + over * over);
      if (over != 0.0)
         o.ohat = (sp.yh * y + sp.t * over) * (1.0 / std::max(yo, 1e-12));
      const V3 q = (over != 0.0 ? (sp.yh * y + sp.t * over) * (-Rr / std::max(yo, 1e-12)) : sp.yh * (-sgn * Rr)) + sp.up * -dz;
      o.qLen = q.Length();
      o.n = o.qLen > 1e-12 ? q * (1.0 / o.qLen) : sp.up * -1.0;
      o.sq = 0.0;
      if (o.Deff <= 0.0)
      {
         o.G = V3();
         o.Gfree = 0.0;
         return;
      }
      const double dt = cen, b = sp.len - a, gradA = (aRaw > 0.0 && aRaw < sp.len) ? 1.0 : 0.0;
      o.Rr = Rr;
      o.dt = dt;
      o.gradA = gradA;
      o.gC = gC;
      o.gR = gR;
      SideLen SL, SR;
      SL.Set(a, dt, Rr);
      SR.Set(b, dt, Rr);
      o.L = SL.val + SR.val;
      o.La = SL.Sb - SR.Sb;
      o.Ld = SL.Sd + SR.Sd;
      o.LR = SL.beta + SR.beta;
      if (wantG)
      {
         o.G = sp.t * ((SL.Sb - SR.Sb) * gradA) + gC * (SL.Sd + SR.Sd) + gR * (SL.beta + SR.beta);
         o.Gfree = o.G.Length();
         o.LP = (SL.Sd + SR.Sd) * o.cenP;
      }
      const V3 ec = sp.yh * -sgn;   // the way the cord is pressed, in the plane
      for (const Obstacle &ob : sp.ob)
      {
         // where the ball's run is at the body's station: only a straight run can be blocked; under the ball's arc the cord lies on the ball, and that is the Item's squeeze
         const bool right = ob.x >= a;
         const SideLen &S = right ? SR : SL;
         if (S.s <= 1e-7)
            continue;
         const double sb = std::sin(S.beta), cb = std::cos(S.beta), Tp = right ? a + Rr * sb : a - Rr * sb, a1 = right ? ob.x - Tp : Tp - ob.x;
         if (a1 <= 0.0 || cb <= 1e-6)
            continue;
         const double far2 = right ? sp.len - ob.x : ob.x, hh = far2 * sb / cb;
         // how far the ball's run is behind the body at its station
         double raw, yl = 0.0, dyl = 0.0;
         V3 mv;
         if (ob.body)
         {
            double g;
            ob.body->Gap(sp.A + sp.t * ob.x + sp.yh * ob.bend + ec * hh, rc, g, mv);
            raw = -g;
         }
         else
         {
            if (sgn * pl.sgn < 0.0)   // the ball is behind the cord: it presses the cord away from the plate
               continue;
            Limit(phiQ, yl, dyl);
            raw = hh + std::min(yl, 0.0);
         }
         if (raw <= 0.0 || o.nEd >= kMaxEdges)
            continue;
         // the run can lift only until it lies on the ball: a straight run has left the ball by a1^2 / 2 R this far from where it let go. The smaller of the two, smoothly, zero at either's zero
         const double ell = a1 * a1 / (2.0 * Rr), r2g = std::sqrt(raw * raw + ell * ell);
         Edge &e = o.ed[o.nEd++];
         e.law = &ob.law;
         e.g = -raw;
         e.ell = ell;
         e.a1 = a1;
         e.a2 = far2;
         e.x = ob.x;
         e.gr = raw * ell / r2g;
         if (!wantG)
            continue;
         const double bx = right ? b : a, D2 = std::max(bx * bx + dt * dt, 1e-18);
         const double dBetaB = -Rr * bx / (D2 * S.s) + dt / D2, dBetaD = -Rr * dt / (D2 * S.s) - bx / D2, sec2 = 1.0 / (cb * cb);
         const V3 gA = sp.t * gradA;
         const V3 gBeta = gA * (right ? -dBetaB : dBetaB) + gC * dBetaD + gR * (1.0 / S.s);
         const double gBetaP = dBetaD * o.cenP;
         const V3 gH = gBeta * (far2 * sec2);                          // grad of the run's depth at the station, through its lever: the rest goes to the far post
         const double hP = gBetaP * far2 * sec2;
         const V3 gRaw = ob.body ? gH * -mv.Dot(ec) : gH;
         const double rawP = ob.body ? 0.0 : hP + (yl < 0.0 ? dyl : 0.0);
         const double sgnT = right ? 1.0 : -1.0;
         const V3 gTp = gA + (gR * sb + gBeta * (Rr * cb)) * sgnT;
         const double gTpP = gBetaP * Rr * cb * sgnT;
         e.da1 = right ? gTp * -1.0 : gTp;
         e.da1P = right ? -gTpP : gTpP;
         const V3 gEll = e.da1 * (a1 / Rr) + gR * (-a1 * a1 / (2.0 * Rr * Rr));
         const double ellP = e.da1P * a1 / Rr, r3 = r2g * r2g * r2g, wR = ell * ell * ell / r3, wE = raw * raw * raw / r3;
         e.dgr = gRaw * wR + gEll * wE;
         e.dgrP = rawP * wR + ellP * wE;
      }
   }
   // Two or more balls pressing a span from one side: the cord's free length is the one shortest path from notch to notch with their circles on its one side, closed form: tangents and arcs. Each run's angle from the same rule as SideLen; a ball whose arc would turn the wrong way is clear of the path and takes no part (a lower hull, ordered along the span).
   // V stays one function of the positions, and C1: a ball joins or leaves with its arc at zero, where its two runs are one straight line, so the length is the same either way and its force (the difference of the runs' directions, and the arc for the radius) starts from zero. With one ball on a side this is the single-ball form exactly. Balls on opposite sides add, group against group.
   template <class Get> void Chain(const Span &sp, const Get &get, const int n, const bool wantG) const
   {
      if (!chain || n < 2)
         return;
      struct Vx { double x, y, r, thIn, sIn; int i; };
      thread_local std::vector<int> id;
      thread_local std::vector<Vx> st_;
      for (const double side : { 1.0, -1.0 })
      {
         id.clear();
         for (int i = 0; i < n; i++)
            if (get(i).Deff > 0.0 && get(i).sg == side)
               id.push_back(i);
         if (id.size() < 2)
            continue;
         std::sort(id.begin(), id.end(), [&](const int p, const int q) { return get(p).a < get(q).a; });
         int endJ = -1, startJ = -1;
         double endE[2] = { 0.0, 0.0 }, startE[2] = { 0.0, 0.0 }, endRoD = 0.0, startRoD = 0.0, baseX = 0.0, baseY = 0.0, endX = sp.len, endY = 0.0;
         bool redo = false;
         const auto Push = [&](const double xx, const double yy, const double rr, const int who) {
            for (;;)
            {
               const Vx &p = st_.back();
               const double dx = xx - p.x, dy = yy - p.y, dr = rr - p.r, X = dx * dx + dy * dy - dr * dr, s = X > 0.0 ? std::sqrt(X) : 0.0, th = std::atan2(dy, dx) - std::atan2(dr, s);
               if (st_.size() >= 2 && th < p.thIn)
               {
                  // a ball clear of the run. If a notch is inside its circle (it sits on the post), the single-ball form ends the cord at the notch's radial point on the circle, so the run ends there instead: the same length where the ball would have left the path, so V doesn't jump. The path's end has moved, so what was clear of the old run is looked at again
                  const auto Radial = [&](const double ex, const double ey, double &px, double &py, double &D) {
                     D = std::max(std::hypot(ex - p.x, ey - p.y), 1e-12);
                     px = p.x + p.r * (ex - p.x) / D;
                     py = p.y + p.r * (ey - p.y) / D;
                     return D < p.r;
                  };
                  double px, py, D;
                  if (who == -1 && endJ < 0 && Radial(sp.len, 0.0, px, py, D))
                  {
                     endJ = p.i;
                     endE[0] = (sp.len - p.x) / D;
                     endE[1] = -p.y / D;
                     endRoD = p.r / D;
                     endX = px;
                     endY = py;
                     redo = true;
                     return;
                  }
                  if (st_.size() == 2 && startJ < 0 && Radial(0.0, 0.0, px, py, D))
                  {
                     startJ = p.i;
                     startE[0] = -p.x / D;
                     startE[1] = -p.y / D;
                     startRoD = p.r / D;
                     baseX = px;
                     baseY = py;
                     redo = true;
                     return;
                  }
                  st_.pop_back();
                  continue;
               }
               st_.push_back({ xx, yy, rr, th, s, who });
               return;
            }
         };
         for (const int i : id)
         {
            Out &o = get(i);
            o.L = sp.len;
            o.La = o.Ld = o.LR = o.Gfree = o.LP = 0.0;
            o.G = V3();
            o.shadow = true;
         }
         do
         {
            redo = false;
            st_.clear();
            st_.push_back({ baseX, baseY, 0.0, 0.0, 0.0, -1 });
            for (const int i : id)
            {
               if (i == endJ || i == startJ)
                  continue;
               const Out &o = get(i);
               Push(o.a, o.dt, o.Rr, i);
               if (redo)
                  break;
            }
            if (!redo)
               Push(endX, endY, 0.0, endJ >= 0 ? -2 : -1);
         } while (redo);
         const auto ArcSlope = [](const Vx &v, const double ex, const double ey, const double sg, double &ux, double &uy) {
            const double dx = ex - v.x, dy = ey - v.y, D2 = std::max(dx * dx + dy * dy, 1e-18);
            ux = -sg * v.r * dy / D2;
            uy = sg * v.r * dx / D2;
         };
         double L = st_.back().sIn;
         for (size_t k = 1; k + 1 < st_.size(); k++)
         {
            const Vx &v = st_[k];
            const double in = v.thIn, out = st_[k + 1].thIn;
            L += v.sIn + v.r * (out - in);
            Out &o = get(v.i);
            o.shadow = false;
            // the runs' directions; with the path's end inside the circle, no run: the slope of the arc to its radial point, as SideLen's
            double ci = std::cos(in), si = std::sin(in), co = std::cos(out), so = std::sin(out);
            if (k == 1 && v.sIn <= 0.0)
               ArcSlope(v, st_[0].x, st_[0].y, 1.0, ci, si);
            if (k + 2 == st_.size() && st_[k + 1].sIn <= 0.0)
               ArcSlope(v, st_[k + 1].x, st_[k + 1].y, 1.0, co, so);
            o.La = ci - co;
            o.Ld = si - so;
            o.LR = out - in;
            if (wantG)
            {
               o.G = sp.t * (o.La * o.gradA) + o.gC * o.Ld + o.gR * o.LR;
               o.Gfree = o.G.Length();
               o.LP = o.Ld * o.cenP;
            }
         }
         // a ball whose notch point the run ends on: the run's pull, through how that point moves with the ball
         const auto OnNotch = [&](const int j, const double ux, const double uy, const double *e, const double RoD, const double sg) {
            Out &o = get(j);
            const double eu = e[0] * ux + e[1] * uy;
            o.shadow = false;
            o.La = sg * (ux - RoD * (ux - e[0] * eu));
            o.Ld = sg * (uy - RoD * (uy - e[1] * eu));
            o.LR = sg * eu;
            if (wantG)
            {
               o.G = sp.t * (o.La * o.gradA) + o.gC * o.Ld + o.gR * o.LR;
               o.Gfree = o.G.Length();
               o.LP = o.Ld * o.cenP;
            }
         };
         // how the length moves with that point: the run's direction, or if the point is inside the next ball's circle too (two balls, one each side of a notch), that ball's arc
         if (endJ >= 0)
         {
            double ux = std::cos(st_.back().thIn), uy = std::sin(st_.back().thIn);
            if (st_.back().sIn <= 0.0 && st_.size() >= 3)
               ArcSlope(st_[st_.size() - 2], st_.back().x, st_.back().y, 1.0, ux, uy);
            OnNotch(endJ, ux, uy, endE, endRoD, 1.0);
         }
         if (startJ >= 0)
         {
            double ux = std::cos(st_[1].thIn), uy = std::sin(st_[1].thIn);
            if (st_[1].sIn <= 0.0 && st_.size() >= 3)
               ArcSlope(st_[1], st_[0].x, st_[0].y, 1.0, ux, uy);
            OnNotch(startJ, ux, uy, startE, startRoD, -1.0);
         }
         // the group's whole length goes on its first ball; only the sum is ever read
         get(id[0]).L = L;
      }
   }
   // The cord's force on each ball now, over all its spans, and the highest tension (diagnostics: nothing reads them)
   void CordForce(const Ball *b, std::vector<V3> &F, double &Tmax) const
   {
      phiQ = phi;
      thread_local std::vector<Out> oo;
      thread_local std::vector<V3> gg;
      oo.resize(nb);
      gg.resize(nb);
      F.assign(nb, V3());
      Tmax = 0.0;
      for (int j = 0; j < ns; j++)
      {
         for (int i = 0; i < nb; i++)
            Length(span[j], tch[(size_t)i * ns + j], b[i].c, b[i].R, true, oo[i]);
         Chain(span[j], [&](const int i) -> Out & { return oo[i]; }, nb, true);
         double L, T;
         Solve(span[j], [&](const int i) -> const Out & { return oo[i]; }, nb, L, T, gg.data());
         for (int i = 0; i < nb; i++)
            F[i] = F[i] - gg[i];
         Tmax = std::max(Tmax, T);
      }
   }
   // GroupStep::Part: the cord's own force on each ball now, added to F (touch_predict's net force; runs/2026-11-22-touch-predict/design.md 2.7). Each span: the stored
   // energy's pull as CordForce has it, and the grip's force at the start state by BeginSpan's own rule at slip 0 (Chord with S = 0: k x0, x0 the start held within f / k),
   // along Eval's axes. No rate term (dashpot, Hunt-Crossley, twist damper): the step's start has no move. Writes no state but phiQ = phi (dVdP is put back)
   // GroupStep::Part (brief_aftercheck2 rule 3): every ball of the group. Eval pushes a ball through its span's Solve wherever the ball dents the span at the step's end or middle
   // (Length at bb.c + dc, bb.c + dc / 2), which the step's move decides: not known at the step's start
   bool PushesBall(const int i) const override { return i >= 0 && i < nb; }
   void BallForceNow(const Ball *b, const int, V3 *F) const override
   {
      phiQ = phi;
      const double dVdPWas = dVdP;
      thread_local std::vector<Out> oo;
      thread_local std::vector<V3> gg;
      oo.resize(nb);
      gg.resize(nb);
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         double L, T;
         if (bandPath)
         {
            POut P;
            if (!PathAt(j, b, nb, nullptr, 0.0, phi, P, false))
               continue;
            T = std::max(sp.k * (P.L - sp.l0), 0.0);
            for (int i = 0; i < nb; i++)
            {
               Dent d;
               DentFill(sp, tch[(size_t)i * ns + j], b[i].c, b[i].R, phi, d, &P, i, &oo[i]);
               gg[i] = oo[i].G * T;
            }
         }
         else
         {
            for (int i = 0; i < nb; i++)
               Length(sp, tch[(size_t)i * ns + j], b[i].c, b[i].R, true, oo[i]);
            Chain(sp, [&](const int i) -> Out & { return oo[i]; }, nb, true);
            Solve(sp, [&](const int i) -> const Out & { return oo[i]; }, nb, L, T, gg.data());
         }
         for (int i = 0; i < nb; i++)
         {
            F[i] = F[i] - gg[i];
            const Out &o = oo[i];
            const double f = grip ? mu * T * o.Gfree : 0.0;
            if (f <= 0.0 || o.Deff <= 0.0)   // (Eval's test at slip 0: no limit, or not touching)
               continue;
            // BeginSpan's grip stiffness and the start held rescaled to it (cordfixed.h BeginSpan)
            const Touch &u = tch[(size_t)i * ns + j];
            const double aw = std::max(o.a, w), bw = std::max(sp.len - o.a, w), l0a = sp.l0 * aw / sp.len, l0b = sp.l0 * bw / sp.len;
            double kT = EA * (1.0 / l0a + 1.0 / l0b), kB = kT / 6.0 * twistScale;
            if (patchShear)
            {
               const double kP = PatchKt(T * o.Gfree, b[i].R);
               kT = kP > 0.0 ? kT * kP / (kT + kP) : 0.0;
               kB = kP > 0.0 && kB > 0.0 ? kB * kP / (kB + kP) : 0.0;
            }
            const double xiT = (kT > u.kT && u.kT > 0.0) ? u.xiT * u.kT / kT : u.xiT;
            const double xiB = (kB > u.kB && u.kB > 0.0) ? u.xiB * u.kB / kB : u.xiB;
            double fT, fB, x1, p0, p1;
            Chord(kT, f, xiT, 0.0, fT, x1, p0, p1);
            Chord(kB, f, xiB, 0.0, fB, x1, p0, p1);
            // Eval's axes at slip 0 (o0 = o1): along the span, and up the span's plane by the across axis bm = n x t
            const V3 nm0 = o.n + o.n;
            const double nl = nm0.Length();
            const V3 nm = nl > 1e-9 ? nm0 * (1.0 / nl) : o.n;
            const V3 bm = nm.Cross(sp.t);
            F[i] = F[i] - sp.t * fT - sp.up * (sp.up.Dot(bm) * fB);
         }
      }
      dVdP = dVdPWas;
   }
   // What a run gains lifted by e off its straight line between two points a1, a2 away, without the cancellation
   static double Lift(const double e, const double a1, const double a2)
   {
      const double r1 = std::sqrt(a1 * a1 + e * e), r2 = std::sqrt(a2 * a2 + e * e);
      return e * e / (r1 + a1) + e * e / (r2 + a2);
   }
   // The whole span at these balls: V, the length, the tension. At each ball the wrap's pull meets the shared law's squash of the ball on the cord, and at each body the lifted run's pull meets its squash: massless series springs, solved out, so V is one function of the positions
   template <class Get> double Solve(const Span &sp, const Get &get, const int n, double &Ltot, double &T, V3 *grad) const
   {
      double Lf = sp.len;
      int on = 0;
      for (int i = 0; i < n; i++)
      {
         const Out &o = get(i);
         Lf += o.L - sp.len;
         on += o.Deff > 0.0 ? 1 : 0;
      }
      T = std::max(sp.k * (Lf - sp.l0), 0.0);
      Ltot = Lf;
      double Vsq = 0.0;
      // the plate pressing the cord, ball or no ball: past the line, each edge lifts the run from it to its post, and the squash takes its share (the same rule as any body on a run). The face between them adds no length
      Edge base[2 + kMaxEdges];
      int nBase = 0, nPlate = 0;
      double dyl = 0.0;
      if (pl.on && &sp == &span[pl.span])
      {
         double yl;
         Limit(phiQ, yl, dyl);
         if (yl > 0.0)
         {
            base[0].law = base[1].law = &pl.law;
            base[0].gr = base[1].gr = yl;
            base[0].a1 = pl.x0;
            base[1].a1 = sp.len - pl.x1;
            base[0].a2 = base[1].a2 = 1e3;
            nBase = nPlate = 2;
         }
      }
      if (sp.bent)   // a body holding the cord at rest: its bend is stored whether a ball is on the cord or not, so a ball's touch changes nothing
         for (const Obstacle &ob : sp.ob)
            if (ob.bend != 0.0 && nBase < 2 + kMaxEdges)
            {
               Edge &e = base[nBase++];
               e.law = &ob.law;
               e.gr = std::fabs(ob.bend);
               e.a1 = ob.x;
               e.a2 = sp.len - ob.x;
            }
      for (int i = 0; i < n; i++)
      {
         const Out &o = get(i);
         for (int k = 0; k < o.nEd; k++)
            o.ed[k].xLast = -1.0;
      }
      if (on > 0 || nBase > 0)
      {
         for (int it = 0; it < 30; it++)
         {
            double add = sp.len;
            Vsq = 0.0;
            for (int k = 0; k < nBase; k++)
            {
               const double lift = Share(base[k], T);
               add += Lift(lift, base[k].a1, base[k].a2);
               Vsq += base[k].law->V(base[k].gr - lift);
            }
            for (int i = 0; i < n; i++)
            {
               const Out &o = get(i);
               if (o.Deff <= 0.0)
                  continue;
               add += o.L - sp.len;
               for (int k = 0; k < o.nEd; k++)
               {
                  const Edge &e = o.ed[k];
                  const double lift = Share(e, T);
                  add += Lift(lift, e.a1, e.a2);
                  Vsq += e.law->V(e.gr - lift);
               }
            }
            Ltot = add;
            const double Tn = std::max(sp.k * (Ltot - sp.l0), 0.0), dT = std::fabs(Tn - T);
            T = Tn;
            if (dT < 1e-11)
               break;
         }
      }
      if (grad)
         dVdP = 0.0;
      if (grad)
         for (int k = 0; k < nPlate; k++)
            dVdP += pl.law.F(base[k].gr - Share(base[k], T)) * dyl;
      if (grad)
         for (int i = 0; i < n; i++)
         {
            const Out &o = get(i);
            grad[i] = V3();
            if (o.Deff <= 0.0)
               continue;
            grad[i] = (sp.t * (o.La * o.gradA) + o.gC * o.Ld + o.gR * o.LR) * T;
            dVdP += T * o.Ld * o.cenP;
            for (int k = 0; k < o.nEd; k++)
            {
               const Edge &e = o.ed[k];
               const double lift = Share(e, T), r1 = std::sqrt(e.a1 * e.a1 + lift * lift);
               const double fe = e.law->F(e.gr - lift), ta = T * -(lift * lift) / (r1 * (r1 + e.a1));
               grad[i] = grad[i] + e.dgr * fe + e.da1 * ta;
               dVdP += e.dgrP * fe + e.da1P * ta;
            }
         }
      return Es(sp, Ltot) + Vsq;
   }
   // The lift at which the run's pull meets the squash (both monotonic: one root; a safeguarded Newton from the same start each time, no state)
   static double Share(const Edge &e, const double T)
   {
      const double hL = e.law->hL;
      double lo = hL > 0.0 ? std::max(0.0, e.gr - hL * (1.0 - 1e-9)) : 0.0, hi = e.gr, x = e.xLast > lo && e.xLast < hi ? e.xLast : 0.5 * (lo + hi);
      for (int it = 0; it < 60; it++)
      {
         const double r1 = std::sqrt(e.a1 * e.a1 + x * x), r2 = std::sqrt(e.a2 * e.a2 + x * x), d = e.gr - x;
         const double f = T * (x / r1 + x / r2) - e.law->F(d);
         if (f > 0.0)
            hi = x;
         else
            lo = x;
         const double fp = T * (e.a1 * e.a1 / (r1 * r1 * r1) + e.a2 * e.a2 / (r2 * r2 * r2)) + e.law->K(d);
         double nx = fp > 0.0 ? x - f / fp : 0.5 * (lo + hi);
         // solved before the bracket is looked at: at the root a Newton move can land on the bracket's own end, and that isn't a reason to start again from its middle
         if (std::fabs(nx - x) < 1e-14 && nx >= lo && nx <= hi)
         {
            x = nx;
            break;
         }
         if (!(nx > lo && nx < hi))
            nx = 0.5 * (lo + hi);
         const bool done = std::fabs(nx - x) < 1e-14;
         x = nx;
         if (done)
            break;
      }
      e.xLast = x;
      return x;
   }
   static double Es(const Span &sp, const double L)
   {
      const double e = L - sp.l0;
      return e > 0.0 ? 0.5 * sp.k * e * e : 0.0;
   }

   // ---- band_path (BandDesign Part D; runs/2026-12-05-band-wire/plan.txt): each span's length is bandpath.h's taut path (posts, stop posts, the plate's corners, the balls'
   // slice circles), with its exact gradient and Hessian; the stretch V = 1/2 k max(L - l0, 0)^2; the dent each ball reads (Hunt-Crossley, the grip's normal, found
   // inside) is the straight line's (BaseY, today's over-the-end branch) with the slice circle Rs = sqrt(Rc^2 - dz^2) always (D3 decision 4); a ball is on the band (u.on, the
   // grip) while its circle is in the path; the kept sides are barriers in the path's search (D4 REVISED). Newton's slope exact (runs/2026-12-05-band-grip/check.py evaluate) ----
   bool bandPath = true;   // [Rubber] band_path, copied at load (FixedCordValues); the spans' path geometry is set at load (SetupPath)
   bool cornerMargin = true;   // [Rubber] band_corner_margin, copied at load (FixedCordValues); into each span's bandpd::Span::cm at load (SetupPath)
   static constexpr double kPlateEdgeM = 1e-3;   // the plate's edge radius, m (its corner circles: edge + rc). ASSUMED: BandDesign B3 (load log 481, the mesh), not measured (lead 2026-12-05, plan question 1)
   struct SpanPath
   {
      double sj = -1.0;   // the header's y is sj yh: its solids (the span's own posts) lie on its -y
      bandpd::Span s{};
   };
   std::vector<SpanPath> spP;
   mutable std::vector<bandpd::Path> ws;   // the header's workspace, one per span (about 80 kB each), sized at load, no state kept between calls
   // the kept path per span (BandDesign D7 REVISED 2026-12-06): band state, in the snapshot (Kept.kp); PathAt starts from it, the full search only where it fails
   mutable std::vector<bandpd::Kept> kp;
   mutable long pathFail = 0;              // evaluations that found no path (or more balls than the header holds): none expected (rule 8; the contact system tells each)
   long pathFailTold = 0;
   int pathSolFull = 0;                    // solids left out at load: more in a span's range than the header holds (bandpd::MAXSOL)
   bool pathPlateFlip = false;             // the plate's push and the span's posts on the same side of the header's frame (a fault: logged at load)
   struct POut
   {
      bool ok = false;
      double L = 0.0;
      int nv = 1;   // 3 per ball (world x, y, z), then phi
      double g[bandpd::MAXNX] = {};
      double H[bandpd::MAXNX][bandpd::MAXNX];   // written (nv x nv) only when PathAt is asked for it (wantH)
      bool in[bandpd::MAXBALL] = {};   // the ball's circle is in the path (its own element or a corner on it): the ball is on the band (u.on, the grip's active test)
   };
   // Reuse, exact (BandDesign D7 REVISED point 4): a span's last PathAt results with the inputs they came from (the balls in the span's frame with their sides, R + rc,
   // the plate angle on the plate's span, the ball count) and the kept path before and after. A call whose inputs and kept path are bitwise the same reads the result and
   // sets the kept path as that call did: the same as computing it again, so the reuse is a pure cache (not in the snapshot). kMemo: entries per span (the step's end,
   // its mid point, and two more), searched newest first
   static constexpr int kMemo = 4;
   struct MemoE
   {
      bool used = false, hasH = false, ok = false;
      int n = 0;
      double Rc = 0.0, ph = 0.0;
      bandpd::Ball bb[bandpd::MAXBALL];
      bandpd::Kept k0, k1;
      POut o;
   };
   struct SpanMemo
   {
      MemoE e[kMemo];
      int next = 0;
   };
   mutable std::vector<SpanMemo> memo;
   // QueryGap's PathDist (D7 REVISED point 4): the span's path with no ball, per (span, plate angle on the plate's span, R + rc), bitwise; the runs and arcs it reads
   struct DistGeo
   {
      bool used = false, ok = false;
      double Rc = 0.0, ph = 0.0;
      int nr = 0, na = 0;
      double run[bandpd::MAXSEQ][4];   // p1, p2 of each straight run (not the zero ones)
      double arc[bandpd::MAXSEQ][6];   // cx, cy, r, side, heading in, turn of each arc read
   };
   mutable std::vector<DistGeo> dg;
   // the found-inside check's cord as it is (InsideNow): per span, its straight runs (nowG: run, nr; ok) and whether they were made in this pass (nowUsed, cleared at each pass's start)
   mutable std::vector<DistGeo> nowG;
   mutable std::vector<char> nowUsed;
   // The ball-free span (D7 REVISED; brief runs/2026-12-06-band-eval): a kept path with no ball circle on it, and every ball clear of its pieces by keptPath's own ball tests, is
   // the ball-free kept path: L and its phi slopes made once per (kept path, R + rc, phi on the plate span) and reused bitwise, the balls' slopes zero. Exact (bandpath.h Free):
   // a pure cache, not in the snapshot
   struct FreeE
   {
      bool used = false;
      double Rc = 0.0, ph = 0.0;
      bandpd::Kept k;
      bandpd::Free f;
   };
   mutable std::vector<FreeE> fr;
   // The span with no ball (brief runs/2026-12-06-band-held): its shape depends only on the plate angle, so the full search with no ball (no history) gives L, its phi slopes
   // and its stored energy: made at load (SetupRest's no-ball PathAt) and kept; on the plate's span kept per plate angle, reused bitwise while the angle is the same. Every
   // no-ball query (Energy(b, 0): CordBand::heldJ each cycle) reads it; the kept path (kp) is neither read nor written. A pure cache, not in the snapshot
   struct NoBallE
   {
      bool used = false, ok = false;
      double ph = 0.0, L = 0.0, g = 0.0, H = 0.0, E = 0.0;
   };
   mutable std::vector<NoBallE> nb0;
   const NoBallE &NoBall(const int j, const double ph) const   // (one call site: PathAt)
   {
      NoBallE &z = nb0[j];
      if (z.used && (!spP[j].s.plate || SameBits(z.ph, ph)))
         return z;
      z.used = true;
      z.ph = ph;
      bandpd::Result r;
      bandpd::evaluate(ws[j], spP[j].s, nullptr, 0, ph, r);
      z.ok = r.ok;
      if (z.ok)
      {
         z.L = r.L;
         z.g = r.g[0];
         z.H = r.H[0][0];
         z.E = Es(span[j], r.L);
      }
      return z;
   }
   static bool SameBits(const double a, const double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
   // a POut's values read by the callers: L, g, in, and H when asked for
   static void CopyOut(POut &d, const POut &s, const int n, const bool wantH)
   {
      d.ok = s.ok;
      d.L = s.L;
      d.nv = s.nv;
      for (int v = 0; v < s.nv; v++)
         d.g[v] = s.g[v];
      for (int i = 0; i < n; i++)
         d.in[i] = s.in[i];
      if (wantH)
         for (int r = 0; r < s.nv; r++)
            for (int c = 0; c < s.nv; c++)
               d.H[r][c] = s.H[r][c];
   }
   static double Cmp(const V3 &v, const int a) { return a == 0 ? v.x : a == 1 ? v.y : v.z; }
   void SetupPath()
   {
      spP.assign((size_t)ns, SpanPath());
      ws.assign((size_t)ns, bandpd::Path());
      kp.assign((size_t)ns, bandpd::Kept());
      memo.assign((size_t)ns, SpanMemo());
      dg.assign((size_t)ns, DistGeo());
      nowG.assign((size_t)ns, DistGeo());
      nowUsed.assign((size_t)ns, 0);
      fr.assign((size_t)ns, FreeE());
      nb0.assign((size_t)ns, NoBallE());
      pathSolFull = 0;
      pathPlateFlip = false;
      for (int j = 0; j < ns && (int)circles.size() >= ns; j++)
      {
         const Span &sp = span[j];
         SpanPath &P = spP[j];
         bandpd::Span &s = P.s;
         const int k0 = j, k1 = (j + 1) % ns;   // span j runs from loop post j to the next (contactsurfacehost.cpp CordEnsure)
         P.sj = (V3(circles[k0].x, circles[k0].y, sp.A.z) - sp.A).Dot(sp.yh) > 0.0 ? -1.0 : 1.0;
         const auto Loc = [&](const Circle &q, double &x, double &y) {
            const V3 w0 = V3(q.x, q.y, sp.A.z) - sp.A;
            x = w0.Dot(sp.t);
            y = P.sj * w0.Dot(sp.yh);
         };
         s.notch[0][0] = s.notch[0][1] = s.notch[1][1] = 0.0;
         s.notch[1][0] = sp.len;
         for (int e = 0; e < 2; e++)
         {
            const Circle &q = circles[e == 0 ? k0 : k1];
            Loc(q, s.post[e][0], s.post[e][1]);
            s.post[e][2] = q.r;
         }
         // every other post and stop post in the span's range (lead answer 3: every solid in the hull)
         s.nsol = 0;
         for (const Circle &q : circles)
         {
            bool own = q.twin;
            for (const int e : { k0, k1 })
               own = own || (std::fabs(circles[e].x - q.x) < 1e-6 && std::fabs(circles[e].y - q.y) < 1e-6);
            double x, y;
            Loc(q, x, y);
            if (own || !(x > -q.r && x < sp.len + q.r))
               continue;
            if (s.nsol >= bandpd::MAXSOL)
            {
               pathSolFull++;
               continue;
            }
            s.sol[s.nsol][0] = x;
            s.sol[s.nsol][1] = y;
            s.sol[s.nsol][2] = q.r;
            s.nsol++;
         }
         s.plate = pl.on && j == pl.span;
         if (s.plate)
         {
            pathPlateFlip = P.sj != pl.sgn;
            s.P.E[0] = pl.x0;
            s.P.E[1] = pl.x1;
            s.P.re = kPlateEdgeM + rc;
            s.P.oN = pl.originN * 1e3;   // the header's G(phi) = -Limit(phi).y, in mm (d2kick Gof)
            s.P.pa = pl.a * 1e3;
            s.P.ph = pl.h * 1e3;
            s.P.rest = pl.rest;
            s.P.rcm = rc * 1e3;
         }
         s.Rc = rc;   // (per call: the ball's R + rc; with no ball only the header's 1e-9 Rc margin and its on-circle tolerance's reach read it)
         s.cm = cornerMargin;
         s.H0 = 0.0;
      }
   }
   // span j's length at the balls c + frac dc (x: the group's unknowns, null: no move) and plate angle ph, and its slopes in world (x, y, z) per ball and phi; wantH: the
   // Hessian too (o.H is not written without it). From the span's kept path (kp), the full search only where it fails; a call with the same inputs and kept path as one of
   // the span's last kMemo reads that one's result (memo)
   bool PathAt(const int j, const Ball *b, const int n, const double *x, const double frac, const double ph, POut &o, const bool wantH) const
   {
      o.ok = false;
      o.nv = 3 * n + 1;
      if (n > bandpd::MAXBALL || j >= (int)spP.size())
      {
         pathFail++;
         return false;
      }
      if (n == 0)   // no ball: the span's no-ball shape (NoBall), the kept path untouched
      {
         const NoBallE &z = NoBall(j, ph);
         if (!z.ok)
         {
            pathFail++;
            return false;
         }
         o.ok = true;
         o.L = z.L;
         o.g[0] = z.g;
         if (wantH)
            o.H[0][0] = z.H;
         return true;
      }
      const Span &sp = span[j];
      const SpanPath &P = spP[j];
      bandpd::Span s = P.s;
      if (n > 0)
         s.Rc = b[0].R + rc;
      bandpd::Ball bb[bandpd::MAXBALL];
      for (int i = 0; i < n; i++)
      {
         const V3 c = x ? b[i].c + V3(x[6 * i], x[6 * i + 1], x[6 * i + 2]) * frac : b[i].c, w0 = c - sp.A;
         bb[i].x = w0.Dot(sp.t);
         bb[i].y = P.sj * w0.Dot(sp.yh);
         bb[i].z = w0.Dot(sp.up);
         bb[i].side = (tch[(size_t)i * ns + j].nh.Dot(sp.yh) >= 0.0 ? 1 : -1) * (P.sj > 0.0 ? 1 : -1);   // the side kept per touch (Touch.nh, D1)
      }
      bandpd::Kept &K = kp[j];
      if (bandpd::keptFree(K))   // the ball-free span: the kept path holds no ball and every ball is clear of it
      {
         FreeE &f = fr[j];
         if (!f.used || !SameBits(f.Rc, s.Rc) || (s.plate && !SameBits(f.ph, ph)) || !bandpd::sameKept(f.k, K))
         {
            f.used = true;
            f.Rc = s.Rc;
            f.ph = ph;
            f.k = K;
            bandpd::makeFree(ws[j], K, s, ph, f.f);
         }
         if (f.f.ok && bandpd::ballsClear(ws[j], f.f, s, bb, n, ph))
         {
            const int ip = o.nv - 1;
            o.ok = true;
            o.L = f.f.L;
            for (int i = 0; i < n; i++)
               o.in[i] = false;
            for (int v = 0; v < ip; v++)
               o.g[v] = 0.0;
            o.g[ip] = f.f.g;
            if (wantH)
            {
               for (int r = 0; r < o.nv; r++)
                  for (int c = 0; c < o.nv; c++)
                     o.H[r][c] = 0.0;
               o.H[ip][ip] = f.f.H;
            }
            return true;
         }
      }
      SpanMemo &M = memo[j];
      for (int q = 1; q <= kMemo; q++)   // the reuse: newest first
      {
         const MemoE &e = M.e[(M.next - q + kMemo) % kMemo];
         if (!e.used || (wantH && !e.hasH) || e.n != n || !SameBits(e.Rc, s.Rc) || (s.plate && !SameBits(e.ph, ph)) || !(bandpd::sameKept(e.k0, K) || bandpd::sameKept(e.k1, K)))   // (k1: a read from the path its search left gives the same bits, fin A1)
            continue;
         bool same = true;
         for (int i = 0; i < n && same; i++)
            same = SameBits(e.bb[i].x, bb[i].x) && SameBits(e.bb[i].y, bb[i].y) && SameBits(e.bb[i].z, bb[i].z) && e.bb[i].side == bb[i].side;
         if (!same)
            continue;
         K = e.k1;
         GroupStep::pieceStats.cordPath[4]++;
         if (!e.ok)
         {
            pathFail++;
            return false;
         }
         CopyOut(o, e.o, n, wantH);
         return true;
      }
      MemoE &e = M.e[M.next];
      M.next = (M.next + 1) % kMemo;
      e.used = true;
      e.hasH = wantH;
      e.n = n;
      e.Rc = s.Rc;
      e.ph = ph;
      for (int i = 0; i < n; i++)
         e.bb[i] = bb[i];
      e.k0 = K;
      bandpd::Result r;
      bandpd::evaluateKept(ws[j], K, s, bb, n, ph, wantH, r);
      e.k1 = K;
      e.ok = r.ok;
      if (GroupStep::Group::CarryCheckOn() && !bandpd::sameKept(e.k0, K))   // (fin A1, VPX_CARRY_CHECK: the search moved the kept path; a read from k1 at these inputs against this one, bit for bit)
      {
         thread_local bandpd::Result r2;
         bandpd::Kept k2 = K;
         bandpd::evaluateKept(ws[j], k2, s, bb, n, ph, wantH, r2);
         bool eq = r2.ok == r.ok && bandpd::sameKept(k2, K) && r2.nseq == r.nseq;
         for (int q = 0; eq && q < r.nseq; q++)
            eq = bandpd::same(r2.seq[q], r.seq[q]);
         if (eq && r.ok)
         {
            eq = SameBits(r2.L, r.L);
            for (int q = 0; eq && q < r.nx; q++)
               eq = SameBits(r2.g[q], r.g[q]);
            for (int q = 0; eq && wantH && q < r.nx * r.nx; q++)
               eq = SameBits(r2.H[q / r.nx][q % r.nx], r.H[q / r.nx][q % r.nx]);
         }
         GroupStep::pieceStats.cordK1[eq ? 1 : 2]++;
         GroupStep::pieceStats.cordK1[0]++;
      }
      if (!r.ok)
      {
         pathFail++;
         return false;
      }
      o.ok = true;
      o.L = r.L;
      for (int i = 0; i < n; i++)
         o.in[i] = false;
      for (int k = 0; k < r.nseq; k++)
         if (r.seq[k].k == bandpd::BALL || r.seq[k].k == bandpd::XC)
            o.in[r.seq[k].j] = true;
      const V3 ax[3] = { sp.t, sp.yh * P.sj, sp.up };   // the header's x, y, z in world
      double A[3][3];
      for (int c = 0; c < 3; c++)
         for (int a = 0; a < 3; a++)
            A[c][a] = Cmp(ax[c], a);
      const int ip = o.nv - 1;
      for (int i = 0; i < n; i++)
         for (int a = 0; a < 3; a++)
         {
            double g = 0.0;
            for (int c = 0; c < 3; c++)
               g += A[c][a] * r.g[3 * i + c];
            o.g[3 * i + a] = g;
            if (!wantH)
               continue;
            double gp = 0.0;
            for (int c = 0; c < 3; c++)
               gp += A[c][a] * r.H[3 * i + c][ip];
            o.H[3 * i + a][ip] = o.H[ip][3 * i + a] = gp;
            for (int k = 0; k < n; k++)
               for (int bq = 0; bq < 3; bq++)
               {
                  double hv = 0.0;
                  for (int c = 0; c < 3; c++)
                     for (int d = 0; d < 3; d++)
                        hv += A[c][a] * A[d][bq] * r.H[3 * i + c][3 * k + d];
                  o.H[3 * i + a][3 * k + bq] = hv;
               }
         }
      o.g[ip] = r.g[ip];
      if (wantH)
         o.H[ip][ip] = r.H[ip][ip];
      CopyOut(e.o, o, n, wantH);
      return true;
   }
   // how far a ball centre c is from span j's path with no ball on it (round its posts, stop posts and the plate's corners at angle ph), in 3-D: the in-plane distance to the
   // path's runs and arcs, with the height off the band's plane. Exact, for QueryGap's bound (no BaseY line). false: no path (counted as a fail)
   bool PathDist(const int j, const V3 &c, const double R, const double ph, double &dist) const
   {
      if (j >= (int)spP.size())
         return false;
      const Span &sp = span[j];
      const SpanPath &P = spP[j];
      DistGeo &q = dg[j];
      if (!q.used || !SameBits(q.Rc, R + rc) || (P.s.plate && !SameBits(q.ph, ph)))   // the path's pieces, made once per (R + rc, and the plate angle on its span)
      {
         bandpd::Span s = P.s;
         s.Rc = R + rc;
         bandpd::Path &p = ws[j];
         int settled;
         p.setup(s, nullptr, 0, ph);
         q.used = true;
         q.Rc = s.Rc;
         q.ph = ph;
         q.ok = p.search(settled) == 0;
         q.nr = q.na = 0;
         if (q.ok)
         {
            for (int k = 0; k + 1 < p.seqn; k++)   // the straight runs (a zero run is a point on its neighbours' arcs)
               if (!p.run[k].zero)
               {
                  double *const rq = q.run[q.nr++];
                  rq[0] = p.run[k].p1[0];
                  rq[1] = p.run[k].p1[1];
                  rq[2] = p.run[k].p2[0];
                  rq[3] = p.run[k].p2[1];
               }
            for (int i = 0; i < p.seqn; i++)   // the arcs: element i's circle from its incoming heading, turning tr[i] (bandpath.h ptat / turn)
            {
               double cx, cy, rr, sg;
               p.circ(p.seq[i], cx, cy, rr, sg);
               if (rr <= 0.0 || p.tr[i] <= 0.0)
                  continue;
               double tin;
               if (i > 0)
                  tin = p.run[i - 1].th;
               else if (p.seq[0].k == bandpd::POST0)
                  tin = bandpd::Path::head(s.post[0][0], s.post[0][1], 1, s.notch[0][0], s.notch[0][1]);
               else
                  continue;
               double *const aq = q.arc[q.na++];
               aq[0] = cx;
               aq[1] = cy;
               aq[2] = rr;
               aq[3] = sg;
               aq[4] = tin;
               aq[5] = p.tr[i];
            }
         }
      }
      if (!q.ok)
      {
         pathFail++;
         return false;
      }
      const V3 w0 = c - sp.A;
      const double px = w0.Dot(sp.t), py = P.sj * w0.Dot(sp.yh), dz = w0.Dot(sp.up), pt[2] = { px, py };
      double d = 1e30;
      for (int k = 0; k < q.nr; k++)
      {
         const double p1[2] = { q.run[k][0], q.run[k][1] }, p2[2] = { q.run[k][2], q.run[k][3] };
         d = std::min(d, bandpd::Path::segdist(px, py, p1, p2));
      }
      for (int k = 0; k < q.na; k++)
      {
         const double cx = q.arc[k][0], cy = q.arc[k][1], rr = q.arc[k][2], sg = q.arc[k][3], tin = q.arc[k][4], tr = q.arc[k][5];
         const double dx = px - cx, dy = py - cy, dc = std::hypot(dx, dy), th = std::atan2(-sg * dx, sg * dy);
         if (dc > 0.0 && bandpd::Path::turn(sg, tin, th) <= tr)
            d = std::min(d, std::fabs(dc - rr));
         else
            for (const double te : { tin, tin - sg * tr })   // the arc's ends
            {
               const double ex = cx - sg * rr * std::sin(te), ey = cy + sg * rr * std::cos(te);
               d = std::min(d, std::hypot(pt[0] - ex, pt[1] - ey));
            }
      }
      dist = std::sqrt(d * d + dz * dz);
      return true;
   }
   // band_path, the found-inside depth (rule 8; TODO 3.10): ball i (off the cord) against the cord as it is: span j's path through the balls on it now (u.on) at their places now,
   // R + rc less the centre's 3-D distance from its STRAIGHT RUNS (height off the band's plane as PathDist takes it). The post arcs are left to the post's own contact (a ball
   // pressing the band on a post is a rubber on a post, ModelStandards 2d). No ball on the span: its no-ball path (PathDist's runs). The path: the span's kept path where it passes
   // keptPath's tests with the balls off the cord left out (then it is the path PathAt holds), else the full search; read only, the kept path is not changed. Made once per span
   // per pass (nowUsed), only for a ball within the cord's reach: within R + rc + kFarM of every element the path can wrap (the straight line A B, its posts, stop posts and bend, the balls
   // on it); the runs lie in their hull. No path: 0 (counted as a fail). The distance is NowDepth's (one copy: the push-out reads the same, pushband brief rule 1)
   double InsideNow(const int j, const Ball *b, const int i) const
   {
      double d = 0.0;
      V3 n;
      return NowDepth(j, b, b[i].c, b[i].R, kFarM, d, n) ? std::max(d, 0.0) : 0.0;
   }
   // the found-inside distance (InsideNow's, and the push-out's band rows: contactsystem.cpp PushOut, pushband brief rule 1): a ball of radius R at c against span j's straight runs
   // through the cord's nb balls b that are on it now (u.on). far: the gate past R + rc (a cost gate: a ball beyond it is clear of every run by more than far). False: beyond the
   // gate, or no path. depth = R + rc less c's 3-D distance from the runs (negative: clear by that much); n: the unit vector from the nearest run point to c (zero on a run)
   bool NowDepth(const int j, const Ball *b, const V3 &c, const double R, const double far, double &depth, V3 &n) const
   {
      n = V3();
      depth = 0.0;
      if (j >= (int)spP.size() || j >= (int)nowG.size())
         return false;
      const Span &sp = span[j];
      const SpanPath &P = spP[j];
      const auto off = [&](const V3 &pc) {   // in-plane distance from the straight line A B
         const V3 w0 = pc - sp.A;
         const double aRaw = w0.Dot(sp.t), a = std::min(std::max(aRaw, 0.0), sp.len), over = aRaw - a, y = w0.Dot(sp.yh);
         return std::sqrt(y * y + over * over);
      };
      const double Rc = R + rc;
      double most = std::max(sp.bendMost, 2.0 * std::max(P.s.post[0][2], P.s.post[1][2]));
      for (int k = 0; k < P.s.nsol; k++)   // the stop posts in the span's range
      {
         const double over = P.s.sol[k][0] - std::min(std::max(P.s.sol[k][0], 0.0), sp.len);
         most = std::max(most, std::hypot(over, P.s.sol[k][1]) + P.s.sol[k][2]);
      }
      int non = 0;
      for (int k = 0; k < nb; k++)
         if (tch[(size_t)k * ns + j].on)
         {
            non++;
            most = std::max(most, off(b[k].c) + b[k].R + rc);
         }
      if (!P.s.plate && off(c) > Rc + far + most)   // (the plate's span: no gate, its corners move)
         return false;
      DistGeo &q = nowG[j];
      if (!nowUsed[j])
      {
         nowUsed[j] = 1;
         q.nr = 0;
         if (non == 0)   // the no-ball path, as today (PathDist counts its own fail)
         {
            double pd = 0.0;
            q.ok = PathDist(j, c, R, phi, pd);
            if (q.ok)
            {
               const DistGeo &z = dg[j];
               q.nr = z.nr;
               for (int k = 0; k < z.nr; k++)
                  for (int e = 0; e < 4; e++)
                     q.run[k][e] = z.run[k][e];
            }
         }
         else
         {
            q.ok = nb <= bandpd::MAXBALL;
            if (q.ok)
            {
               bandpd::Span s = P.s;
               s.Rc = b[0].R + rc;   // as PathAt
               bandpd::Ball bb[bandpd::MAXBALL];
               for (int k = 0; k < nb; k++)   // as PathAt
               {
                  const V3 w0 = b[k].c - sp.A;
                  bb[k].x = w0.Dot(sp.t);
                  bb[k].y = P.sj * w0.Dot(sp.yh);
                  bb[k].z = w0.Dot(sp.up);
                  bb[k].side = (tch[(size_t)k * ns + j].nh.Dot(sp.yh) >= 0.0 ? 1 : -1) * (P.sj > 0.0 ? 1 : -1);
               }
               bandpd::Path &p = ws[j];
               p.setup(s, bb, nb, phi);
               for (int k = 0; k < nb; k++)   // the balls off the cord are not in its path
                  if (!tch[(size_t)k * ns + j].on)
                     p.has[k] = false;
               int settled = 0;
               q.ok = bandpd::keptPath(p, kp[j]) || p.search(settled) == 0;
               for (int k = 0; q.ok && k + 1 < p.seqn; k++)
                  if (!p.run[k].zero)
                  {
                     double *const rq = q.run[q.nr++];
                     rq[0] = p.run[k].p1[0];
                     rq[1] = p.run[k].p1[1];
                     rq[2] = p.run[k].p2[0];
                     rq[3] = p.run[k].p2[1];
                  }
            }
            if (!q.ok)
               pathFail++;
         }
      }
      if (!q.ok || q.nr == 0)
         return false;
      const V3 w0 = c - sp.A;
      const double px = w0.Dot(sp.t), py = P.sj * w0.Dot(sp.yh), dz = w0.Dot(sp.up);
      double d = 1e30;
      int kn = 0;
      for (int k = 0; k < q.nr; k++)
      {
         const double p1[2] = { q.run[k][0], q.run[k][1] }, p2[2] = { q.run[k][2], q.run[k][3] };
         const double dk = bandpd::Path::segdist(px, py, p1, p2);
         if (dk < d)
            kn = k;
         d = std::min(d, dk);
      }
      const double dist = std::sqrt(d * d + dz * dz);
      depth = Rc - dist;
      if (dist > 0.0)   // the nearest point of run kn (segdist's own projection) to c, in the span's frame (y = sj yh)
      {
         const double *const r = q.run[kn], vx = r[2] - r[0], vy = r[3] - r[1], ll = vx * vx + vy * vy;
         const double u = ll == 0 ? 0.0 : std::fmax(0.0, std::fmin(1.0, ((px - r[0]) * vx + (py - r[1]) * vy) / ll));
         n = (sp.t * (px - r[0] - u * vx) + sp.yh * (P.sj * (py - r[1] - u * vy)) + sp.up * dz) * (1.0 / dist);
      }
      return true;
   }
   // pushband (brief rule 2): ball i of the cord's balls on span j (the cord wraps it: its stretch is the stored state); and every pass's found-inside paths made again
   bool OnSpan(const int i, const int j) const { return i >= 0 && i < nb && j >= 0 && j < ns && tch[(size_t)i * ns + j].on; }
   void NowFresh() const { std::fill(nowUsed.begin(), nowUsed.end(), (char)0); }
   // BaseY with its second slopes: y, d/da, d2/da2, d/dphi, d2/da dphi, d2/dphi2 (the same formulas, the plate at angle ph)
   struct Base2 { double y = 0.0, ya = 0.0, yaa = 0.0, yp = 0.0, yap = 0.0, ypp = 0.0; };
   static void SoftMin2(const double a, const double len, const double x0, const double x1, const double w, double &s2, double &d1, double &d2)
   {
      const double p = a / x0, q = (len - a) / (len - x1), e1 = w / x0, e2 = w / (len - x1);
      const double r1 = std::sqrt((p - 1.0) * (p - 1.0) + e1 * e1), s1 = 0.5 * (p + 1.0 - r1), ds1 = 0.5 * (1.0 - (p - 1.0) / r1) / x0, dds1 = -0.5 * e1 * e1 / (r1 * r1 * r1 * x0 * x0);
      const double r2 = std::sqrt((s1 - q) * (s1 - q) + e2 * e2), dq = -1.0 / (len - x1), v = s1 - q, dv = ds1 - dq;
      s2 = 0.5 * (s1 + q - r2);
      d1 = 0.5 * (ds1 + dq - v * dv / r2);
      d2 = 0.5 * (dds1 - dv * dv * e2 * e2 / (r2 * r2 * r2) - v * dds1 / r2);
   }
   Base2 BaseY2(const Span &sp, const double a, const double ph) const
   {
      Base2 b;
      double s2, d1, d2;
      if (sp.bent)
         for (const Obstacle &ob : sp.ob)
            if (ob.bend != 0.0)
            {
               SoftMin2(a, sp.len, ob.x, ob.x, w, s2, d1, d2);
               b.y += ob.bend * s2;
               b.ya += ob.bend * d1;
               b.yaa += ob.bend * d2;
            }
      if (!pl.on || &sp != &span[pl.span])
         return b;
      double yl, dy;
      Limit(ph, yl, dy);
      if (yl <= 0.0)
         return b;
      const double t = ph + pl.rest, ct = std::cos(t), st = std::sin(t), Aa = pl.a + rc;
      const double ddy = Aa * (1.0 / ct + 2.0 * st * st / (ct * ct * ct)) + 2.0 * pl.h * st / (ct * ct * ct);
      const double yr = yl < w ? yl * yl / (2.0 * w) : yl - 0.5 * w, dyr = yl < w ? yl / w : 1.0, ddyr = yl < w ? 1.0 / w : 0.0;
      SoftMin2(a, sp.len, pl.x0, pl.x1, w, s2, d1, d2);
      b.y += pl.sgn * yr * s2;
      b.ya += pl.sgn * yr * d1;
      b.yaa += pl.sgn * yr * d2;
      b.yp = pl.sgn * dyr * dy * s2;
      b.yap = pl.sgn * dyr * dy * d1;
      b.ypp = pl.sgn * (ddyr * dy * dy + dyr * ddy) * s2;
      return b;
   }
   // the dent a ball reads (D3 decision 4, today's form): D = Rs - cen, Rs the slice circle (none: 0); cen = sgn (y - BaseY) at the station, and behind the span's end
   // (today's over-the-end branch, Length) the distance to the end in the plane, either side: cen = |(y, over)|. Its slopes in world (gR - gC), with the plate's angle
   // (-cenP); cen's second slopes Cxx (world 3x3), Cxp, cpp and Rs's Rzz; the way to the cord in the plane e (n = (-Rs e - dz up) / Rc) and its slopes dE, dEp
   struct Dent
   {
      double D = 0.0, Deff = 0.0, Rs = 0.0, dz = 0.0, sgn = 1.0, a = 0.0, cenP = 0.0, cpp = 0.0, Rzz = 0.0;
      double Cxx[3][3] = {}, Cxp[3] = {}, dE[3][3] = {}, dEp[3] = {};
      V3 gC, gR, e;
   };
   void DentAt(const Span &sp, const Touch &u, const V3 &c, const double R, const double ph, Dent &d) const
   {
      const double Rc = R + rc;
      const V3 w0 = c - sp.A;
      const double aRaw = w0.Dot(sp.t), ia = aRaw > 0.0 && aRaw < sp.len ? 1.0 : 0.0;
      d.a = std::min(std::max(aRaw, 0.0), sp.len);
      const double over = aRaw - d.a;
      const Base2 bs = BaseY2(sp, d.a, ph);
      const double y = w0.Dot(sp.yh) - bs.y;
      d.dz = w0.Dot(sp.up);
      d.sgn = u.on ? (u.nh.Dot(sp.yh) >= 0.0 ? 1.0 : -1.0) : (y >= 0.0 ? 1.0 : -1.0);
      const double qq = Rc * Rc - d.dz * d.dz;
      d.Rs = qq > 0.0 ? std::sqrt(qq) : 0.0;
      d.gR = qq > 0.0 ? sp.up * (-d.dz / d.Rs) : V3();
      d.Rzz = qq > 0.0 ? -Rc * Rc / (d.Rs * d.Rs * d.Rs) : 0.0;
      if (over == 0.0)
      {
         d.gC = sp.yh * d.sgn - sp.t * (d.sgn * bs.ya * ia);
         d.cenP = -d.sgn * bs.yp;
         d.cpp = -d.sgn * bs.ypp;
         for (int a = 0; a < 3; a++)
         {
            for (int k = 0; k < 3; k++)
               d.Cxx[a][k] = -d.sgn * bs.yaa * ia * Cmp(sp.t, a) * Cmp(sp.t, k);
            d.Cxp[a] = -d.sgn * bs.yap * ia * Cmp(sp.t, a);
         }
         d.e = sp.yh * d.sgn;
         d.D = d.Rs - d.sgn * y;
      }
      else
      {
         // behind the end: cen = sqrt(y^2 + over^2), the station fixed at the end (BaseY's y there still moves with the plate's angle)
         const double yy = std::max(std::sqrt(y * y + over * over), 1e-12);
         d.gC = (sp.yh * y + sp.t * over) * (1.0 / yy);
         d.cenP = -bs.yp * y / yy;
         d.cpp = -bs.ypp * y / yy + bs.yp * bs.yp * over * over / (yy * yy * yy);
         const double gy = y / yy;
         for (int a = 0; a < 3; a++)
         {
            for (int k = 0; k < 3; k++)
               d.Cxx[a][k] = (Cmp(sp.yh, a) * Cmp(sp.yh, k) + Cmp(sp.t, a) * Cmp(sp.t, k) - Cmp(d.gC, a) * Cmp(d.gC, k)) / yy;
            d.Cxp[a] = -bs.yp / yy * (Cmp(sp.yh, a) - Cmp(d.gC, a) * gy);
         }
         d.e = d.gC;
         for (int a = 0; a < 3; a++)
         {
            for (int k = 0; k < 3; k++)
               d.dE[a][k] = d.Cxx[a][k];
            d.dEp[a] = d.Cxp[a];
         }
         d.D = d.Rs - yy;
      }
      d.Deff = d.D;
   }
   // what the rest of the part reads of a ball on a span (Out), from the path and the dent
   void FillOut(Out &o, const Dent &d, const POut &P, const int i, const double R, const Span &sp) const
   {
      o.D = d.D;
      o.Deff = d.Deff;
      o.gap = -d.Deff;
      o.a = d.a;
      o.Rc = R + rc;
      o.G = V3(P.g[3 * i], P.g[3 * i + 1], P.g[3 * i + 2]);
      o.Gfree = o.G.Length();
      o.LP = P.g[P.nv - 1];
      o.n = (d.e * -d.Rs + sp.up * -d.dz) * (1.0 / (R + rc));   // centre to the cord, the slice circle always (check.py nvec; behind an end toward the end, as Length)
      o.in = P.in[i];
   }
   // Every band_path dent (and, o not null, what the part reads of it, from the path P's slopes for ball i) is made here and only here, out of line: one compiled copy, so
   // each value has one rounding wherever it is asked for (/fp:fast rounds an inlined copy at each site its own way: runs/2026-12-06-band-helpers V2, o.n by 1 ulp)
#if defined(_MSC_VER)
   __declspec(noinline)
#else
   __attribute__((noinline))
#endif
   void DentFill(const Span &sp, const Touch &u, const V3 &c, const double R, const double ph, Dent &d, const POut *P = nullptr, const int i = 0, Out *o = nullptr) const
   {
      DentAt(sp, u, c, R, ph, d);
      if (o != nullptr)
         FillOut(*o, d, *P, i, R, sp);
   }
   // the step's start: L0, V0, T and each ball's dent and slopes (st[].o0)
   bool StartPath(const Ball *b, const int j, double &T)
   {
      const Span &sp = span[j];
      POut P;
      T = 0.0;
      GroupStep::pieceStats.cordPath[1]++;
      if (!PathAt(j, b, nb, nullptr, 0.0, phi, P, false))
      {
         L0S[j] = std::numeric_limits<double>::quiet_NaN();
         return false;
      }
      L0S[j] = P.L;
      V0S[j] = Es(sp, P.L);
      T = std::max(sp.k * (P.L - sp.l0), 0.0);
      for (int i = 0; i < nb; i++)
      {
         const size_t q = (size_t)i * ns + j;
         const Touch &u = tch[q];
         Out &o = st[q].o0;
         Dent d;
         DentFill(sp, u, b[i].c, b[i].R, phi, d, &P, i, &o);
      }
      return true;
   }
   static double MaxEig3(const double A[3][3])
   {
      const double p1 = A[0][1] * A[0][1] + A[0][2] * A[0][2] + A[1][2] * A[1][2], q = (A[0][0] + A[1][1] + A[2][2]) / 3.0;
      if (p1 <= 0.0)
         return std::max({ A[0][0], A[1][1], A[2][2] });
      const double p2 = (A[0][0] - q) * (A[0][0] - q) + (A[1][1] - q) * (A[1][1] - q) + (A[2][2] - q) * (A[2][2] - q) + 2.0 * p1, p = std::sqrt(p2 / 6.0);
      double B[3][3];
      for (int r = 0; r < 3; r++)
         for (int c = 0; c < 3; c++)
            B[r][c] = (A[r][c] - (r == c ? q : 0.0)) / p;
      const double r = 0.5 * (B[0][0] * (B[1][1] * B[2][2] - B[1][2] * B[2][1]) - B[0][1] * (B[1][0] * B[2][2] - B[1][2] * B[2][0]) + B[0][2] * (B[1][0] * B[2][1] - B[1][1] * B[2][0]));
      const double an = r <= -1.0 ? kPi_ / 3.0 : r >= 1.0 ? 0.0 : std::acos(r) / 3.0;
      return q + 2.0 * p * std::cos(an);
   }
   // the step's facts (D5): the stretch's stiffness the ball feels, the largest eigenvalue of its block of V's Hessian k g g^T + T H at the start (lead answer 6); the
   // approach from the dent (its exact slope gR - gC)
   void StepFactsPath(const Ball *b, GroupStep::StepFactList &f)
   {
      for (int j = 0; j < ns; j++)
      {
         const Span &sp = span[j];
         POut P;
         GroupStep::pieceStats.cordPath[0]++;
         if (!PathAt(j, b, nb, nullptr, 0.0, phi, P, true))
            continue;
         const double T = std::max(sp.k * (P.L - sp.l0), 0.0);
         startV[j] = Es(sp, P.L);
         startT[j] = T;
         for (int i = 0; i < nb; i++)
         {
            const size_t q = (size_t)i * ns + j;
            const Touch &u = tch[q];
            Out &o = st[q].o0;
            Dent d;
            DentFill(sp, u, b[i].c, b[i].R, phi, d, &P, i, &o);
            double K[3][3];
            for (int a = 0; a < 3; a++)
               for (int c = 0; c < 3; c++)
                  K[a][c] = P.L > sp.l0 ? sp.k * P.g[3 * i + a] * P.g[3 * i + c] + T * P.H[3 * i + a][3 * i + c] : 0.0;
            const double omega = std::sqrt(std::max(MaxEig3(K), 0.0) / b[i].m);
            if (d.Deff > 0.0)
               f.Stiffness(omega, false, 100);
            else
            {
               const V3 gD = d.gR - d.gC;
               const double rate = gD.Dot(b[i].v), m = b[i].m;
               if (rate > 1e-6 && -d.Deff < 0.05)
                  f.Approach(std::max(-d.Deff, 0.0), rate, omega, 102, [&f, gD, i, m] { return gD.Dot(f.BallF(i)) / m; });
            }
         }
      }
      startReady = true;
   }
   // Chord's slope in the slip S at the same k, f, xi0 (check.py chord: fS)
   static double ChordDS(const double k, const double f, const double xi0, const double S, const double fc)
   {
      if (k <= 0.0 || f <= 0.0)
         return 0.0;
      const double lim = f / k, x0 = std::min(std::max(xi0, -lim), lim), xi1 = x0 + S;
      if (std::fabs(S) <= 1e-14)
         return 0.5 * k;
      const double dPsi = std::fabs(xi1) <= lim ? k * xi1 : (xi1 > 0.0 ? f : -f);
      return (dPsi - fc) / S;
   }
   // the plate's stadium (Part D2): the corner circles' centre segment, at the cord's height, the face's line less re; a ball centre's height off the plane, its in-plane
   // distance from the cord's outline round the plate (aa), from the segment (Din) and the direction, and whether it is past a corner's station
   void PlateStadium(const V3 &c, const double ph, double &dz, double &aa, double &Din, V3 &ein, bool &corner) const
   {
      const Span &sp = span[pl.span];
      const double re = kPlateEdgeM + rc;
      const V3 up = sp.yh * pl.sgn, w0 = c - sp.A;
      const double xa = w0.Dot(sp.t), u = std::min(std::max(xa, pl.x0), pl.x1);
      corner = xa < pl.x0 || xa > pl.x1;
      const V3 d = c - PlateLift(ph) - (sp.A + sp.t * u - up * re);   // (in the plate's frame: the ball centre less its lift)
      dz = d.Dot(sp.up);
      const V3 din = d - sp.up * dz;
      Din = din.Length();
      ein = Din > 0.0 ? din * (1.0 / Din) : up;
      aa = Din - re;
   }
   bool EvalSpanPath(const int j, const double *x, const int off, const double h, V3 *F, V3 *M, GroupStep::Jac J, const double dphi, const double phi1, const double phm, const bool plDof, double &tauCord);

private:
   static constexpr double kPi_ = 3.14159265358979323846;
   // A grip axis inside a step: its limit and the start held, Coulomb's elastic-plastic energy; the chord's force over the slip S; the energies at both ends
   static void Chord(const double k, const double f, const double xi0, const double S, double &fc, double &xi1, double &p0, double &p1)
   {
      if (k <= 0.0 || f <= 0.0)
      {
         fc = 0.0;
         xi1 = 0.0;
         p0 = p1 = 0.0;
         return;
      }
      const double lim = f / k, x0 = std::min(std::max(xi0, -lim), lim);
      xi1 = x0 + S;
      const auto Psi = [&](const double z) {
         const double az = std::fabs(z);
         return az <= lim ? 0.5 * k * z * z : f * az - 0.5 * f * lim;
      };
      p0 = 0.5 * k * x0 * x0;
      p1 = Psi(xi1);
      if (std::fabs(S) > 1e-14)
         fc = (p1 - p0) / S;
      else
         fc = k * x0;
   }
   // d fc / d f of Chord at the same k, xi0, S (grip_in_step's slope): through the energy beyond the limit, f |xi1| - f lim / 2, and the start held at the limit when it was beyond it
   static double ChordDf(const double k, const double f, const double xi0, const double S)
   {
      if (k <= 0.0 || f <= 0.0)
         return 0.0;
      const double lim = f / k;
      const bool cut = std::fabs(xi0) > lim;
      const double s0 = xi0 > 0.0 ? 1.0 : -1.0, x0 = cut ? s0 * lim : xi0, dx0 = cut ? s0 / k : 0.0, xi1 = x0 + S;
      if (std::fabs(S) <= 1e-14)
         return k * dx0;
      const double dp0 = k * x0 * dx0;
      const double dp1 = std::fabs(xi1) <= lim ? k * xi1 * dx0 : std::fabs(xi1) + f * (xi1 > 0.0 ? 1.0 : -1.0) * dx0 - lim;
      return (dp1 - dp0) / S;
   }
   struct Scr
   {
      Out o0, o1, om;
      double lossS = 0.0, lossTw = 0.0;
      double kT = 0.0, kB = 0.0, xiT = 0.0, xiB = 0.0, xiT1 = 0.0, xiB1 = 0.0, f = 0.0, lossK = 0.0, pT0 = 0.0, pT1 = 0.0, pB0 = 0.0, pB1 = 0.0;
   };
   static constexpr double kFarM = 5e-3, kFarMove = 4e-3;   // a span is skipped when clear of every ball by this, and while no ball's move this step passes the smaller figure (the rounding of a coming-down ball's line is 0.3 mm)
   std::vector<char> farS;
   bool startReady = false;   // StepFacts has left each ball's length at the positions now in st[].o0
   std::vector<double> startV, startT;
   std::vector<Scr> st;
   std::vector<double> V0S, dLS, TdS, TmS, L0S;   // (L0S: band_path, the span's length at the step's start)
   std::vector<V3> gv;
   bool gFreed = false;
   double gTauPinned = 0.0;
   static constexpr double kArm = 0.05;   // the distance that makes the plate's angle a length, in the solver's rows and in sharing the closure
   double gLoad = 0.0, gRestL = 0.0, gPivotL = 0.0, gCordTau = 0.0;
   double gI0 = 1.0, gp0 = 0.0, gVolts = 0.0, gAlpha = 0.0, gPlateLoss = 0.0, gCoilW = 0.0, gPinJ = 0.0;
   bool gCoilLive = false;   // volts on or current flowing: otherwise the coil costs nothing
   FlipperModel::Kin gKin0{ 0.0, 0.0, 0.0 };   // the link at the step's start
   CoilModel::OverMove gOver;
   const Ball *b0 = nullptr;
};
// What the ball meets on the plate: the cord lying on the face at the cord's height, a straight tube carried by the plate. The ring's Item, the same code; the group books its reaction on the plate
class PlateTube : public GroupStep::Shape
{
public:
   const Part *pt = nullptr;
   void Probe(const V3 &c, const double R, GroupStep::Hit &h, bool /*startPressed*/) const override
   {
      const Span &sp = pt->span[pt->pl.span];
      double dy;
      const V3 lift = pt->PlateLift(pt->phi + (trial ? trial[0] : 0.0), &dy);
      if (pt->bandPath)
      {
         // the cord on the plate (Part D2): its centre on the stadium round the plate's corner circles (radius re = edge + rc, centres on the face's line less re). On the face
         // a straight tube as before; past a corner station the ring round that corner (PostShape's torus, radius re). One Item: the distance to the segment is C1 at the joins
         double dz, aa, Din;
         V3 ein;
         bool corner;
         pt->PlateStadium(c, pt->phi + (trial ? trial[0] : 0.0), dz, aa, Din, ein, corner);
         const double dist = std::sqrt(aa * aa + dz * dz), na = dist > 0.0 ? aa / dist : 1.0, nz = dist > 0.0 ? dz / dist : 0.0, R1 = R * pt->rc / (R + pt->rc);
         h.delta = R + pt->rc - dist;
         h.n = ein * na + sp.up * nz;
         if (corner)
         {
            const double kLong = RubberContact::TubeAlongCurvature(1.0 / (Part::kPlateEdgeM + pt->rc), pt->rc, na);
            h.reff = std::sqrt(R1 / std::max(1.0 / R + kLong, 0.05 / R));
            h.curvDist = Din;
         }
         else
         {
            h.reff = std::sqrt(R1 * R);
            h.curvDist = 0.0;
         }
         h.grad = 1.0;
         h.nc = 1;
         const V3 vq = sp.yh * pt->pl.sgn * dy;
         h.c[0].Set(0, h.n.Dot(vq), vq, V3());
         return;
      }
      const V3 up = sp.yh * pt->pl.sgn, p0 = sp.A + sp.t * pt->pl.x0 + lift, dp = sp.t * (pt->pl.x1 - pt->pl.x0);
      const double ll = dp.Dot(dp), u = std::min(std::max((c - p0).Dot(dp) / ll, 0.0), 1.0);
      const V3 d = c - (p0 + dp * u);
      const double dist = std::max(d.Length(), 1e-12), Rc = R + pt->rc, R1 = R * pt->rc / (R + pt->rc);
      h.delta = Rc - dist;
      h.n = d * (1.0 / dist);
      h.reff = std::sqrt(R1 * R);
      h.curvDist = 0.0;
      h.grad = 1.0;
      h.nc = 1;
      const V3 vq = up * dy;
      h.c[0].Set(0, h.n.Dot(vq), vq, V3());
   }
   // kept gap (StepListDesign 8.4): the tube is rigid and only translates with the plate by its lift, so in the ball centre less the lift (PlateLift, at the plate's angle now)
   // it stands still and a ball's distance to it changes no faster than that centre moves
   bool KeptFrame(const V3 &c, V3 &out) const override
   {
      out = c - pt->PlateLift(pt->phi);
      return true;
   }
   // the part finder, the path test's motion term (group A; GroupStep::Shape::PathMotion): the tube's core is a segment along the span carried across it (up) by the face's offset
   // yl(phi) (Limit) as the plate turns by trial[0] (null: no move), a translation. The most it moves from its middle place over the step is yl's largest change from yl(phi middle) over
   // [phi, phi + dq]: at an end or at yl's one turning point (dyl/dtheta = ((a + rc) sin theta + h) / cos^2 theta = 0, theta = phi + rest); m is twice that. Its probe is the exact
   // distance to the segment less rc at any range
   double PathMotion(const V3 &, double, double) const override
   {
      const double dq = trial ? trial[0] : 0.0, ph0 = pt->phi, ph1 = pt->phi + dq, lo = std::min(ph0, ph1), hi = std::max(ph0, ph1);
      double y0, y1, ym, dy;
      pt->Limit(ph0, y0, dy);
      pt->Limit(ph1, y1, dy);
      pt->Limit(pt->phi + 0.5 * dq, ym, dy);
      double dev = std::max(std::fabs(y0 - ym), std::fabs(y1 - ym));
      const double A = pt->pl.a + pt->rc;
      if (A != 0.0 && std::fabs(pt->pl.h / A) < 1.0)
      {
         const double phS = std::asin(-pt->pl.h / A) - pt->pl.rest;
         if (phS > lo && phS < hi)
         {
            double yS;
            pt->Limit(phS, yS, dy);
            dev = std::max(dev, std::fabs(yS - ym));
         }
      }
      return 2.0 * dev;
   }
};
// band_path: one span's terms in Eval (plan.txt C; the exact Jacobian is check.py evaluate()'s, term by term). v: (x, y, z) per ball and phi; the part's unknowns l: (dc, dw)
// per ball, then phi (off, only while the plate is free)
inline bool Part::EvalSpanPath(const int j, const double *x, const int off, const double h, V3 *F, V3 *M, GroupStep::Jac J, const double dphi, const double phi1, const double phm, const bool plDof, double &tauCord)
{
   using bandpd::MAXNX;
   const Span &sp = span[j];
   if (!std::isfinite(L0S[j]))
      return false;
   POut P1, Pm;
   GroupStep::pieceStats.cordPath[2]++;   // (one per round per span: two reads, the step's end and middle)
   if (!PathAt(j, b0, nb, x, 1.0, phi1, P1, false) || !PathAt(j, b0, nb, x, 0.5, phm, Pm, static_cast<bool>(J)))
      return false;
   const int nv = 3 * nb + 1, ip = nv - 1, nl = 6 * nb + 1;
   const auto LofV = [&](const int v) { return v < ip ? 6 * (v / 3) + v % 3 : 6 * nb; };
   const auto Col = [&](const int l) { return l < 6 * nb ? l : (plDof ? off : -1); };
   double dv[MAXNX], Wv[MAXNX], dn = 0.0;
   for (int i = 0; i < nb; i++)
      for (int a = 0; a < 3; a++)
      {
         dv[3 * i + a] = x[6 * i + a];
         Wv[3 * i + a] = 1.0;
      }
   dv[ip] = dphi;
   Wv[ip] = kArm * kArm;
   for (int v = 0; v < nv; v++)
      dn += Wv[v] * dv[v] * dv[v];
   const double L0 = L0S[j], L1 = P1.L, Lm = Pm.L;
   const double Tm = std::max(sp.k * (Lm - sp.l0), 0.0), T1 = std::max(sp.k * (L1 - sp.l0), 0.0), V1 = Es(sp, L1), V0 = V0S[j];
   TmS[j] = Tm;
   maxT = std::max(maxT, T1);
   // the stretch: V's mid-step slope Tm g, closed along the move to the exact difference of V (Gonzalez over the whole span, as today)
   double gV[MAXNX], mid = 0.0, gdSum = 0.0;
   for (int v = 0; v < nv; v++)
   {
      gV[v] = Tm * Pm.g[v];
      mid += gV[v] * dv[v];
      gdSum += Pm.g[v] * dv[v];
   }
   const double missV = (V1 - V0) - mid, roundV = std::numeric_limits<double>::epsilon() * (std::fabs(V1) + std::fabs(V0) + 2.0 * Tm * Lm);
   const double close = dn > 1e-24 && std::fabs(missV) > roundV ? missV / dn : 0.0;
   // the cord's own loss: the dashpot on the stretch rate, along L's closed path
   const double eta = EA * tanD / (2.0 * kPi_ * refHz), dLf = L1 - L0, Td = eta * dLf / (h * sp.l0), cEta = eta / (h * sp.l0);
   dLS[j] = dLf;
   TdS[j] = Td;
   const double rsAll = dn > 1e-24 ? (dLf - gdSum) / dn : 0.0;
   double Gd[MAXNX];
   for (int v = 0; v < nv; v++)
      Gd[v] = Pm.g[v] + Wv[v] * dv[v] * rsAll;
   for (int i = 0; i < nb; i++)
   {
      const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]);
      F[i] = F[i] - V3(gV[3 * i], gV[3 * i + 1], gV[3 * i + 2]) - dc * close - V3(Gd[3 * i], Gd[3 * i + 1], Gd[3 * i + 2]) * Td;
   }
   tauCord -= gV[ip] + kArm * kArm * dphi * close + Gd[ip] * Td;
   if (J)
   {
      // h [0.5 HV + W close + W dv drV^T] + h [Td (0.5 Hm + W rsAll + W dv drL^T) + Gd cEta g1^T]  (check.py gonz, dashpot)
      double HV[MAXNX][MAXNX], drV[MAXNX], drL[MAXNX];
      const bool taut = Lm > sp.l0;
      for (int r = 0; r < nv; r++)
         for (int c = 0; c < nv; c++)
            HV[r][c] = taut ? sp.k * Pm.g[r] * Pm.g[c] + Tm * Pm.H[r][c] : 0.0;
      for (int r = 0; r < nv; r++)
      {
         double hv = 0.0, hl = 0.0;
         for (int c = 0; c < nv; c++)
         {
            hv += HV[r][c] * dv[c];
            hl += Pm.H[r][c] * dv[c];
         }
         drV[r] = close != 0.0 ? (T1 * P1.g[r] - gV[r] - 0.5 * hv - 2.0 * close * Wv[r] * dv[r]) / dn : 0.0;
         drL[r] = dn > 1e-24 ? (P1.g[r] - Pm.g[r] - 0.5 * hl - 2.0 * rsAll * Wv[r] * dv[r]) / dn : 0.0;
      }
      for (int r = 0; r < nv; r++)
      {
         const int ur = Col(LofV(r));
         if (ur < 0)
            continue;
         for (int c = 0; c < nv; c++)
         {
            const int uc = Col(LofV(c));
            if (uc < 0)
               continue;
            const double dgV = 0.5 * HV[r][c] + (r == c ? Wv[r] * close : 0.0) + Wv[r] * dv[r] * drV[c];
            const double dGd = 0.5 * Pm.H[r][c] + (r == c ? Wv[r] * rsAll : 0.0) + Wv[r] * dv[r] * drL[c];
            J[ur][uc] += h * (dgV + Td * dGd + Gd[r] * cEta * P1.g[c]);
         }
      }
   }
   for (int i = 0; i < nb; i++)
   {
      const Ball &bb = b0[i];
      const Touch &u = tch[(size_t)i * ns + j];
      Scr &q = st[(size_t)i * ns + j];
      const V3 dc(x[6 * i], x[6 * i + 1], x[6 * i + 2]), dw(x[6 * i + 3], x[6 * i + 4], x[6 * i + 5]);
      const int b3 = 3 * i;
      Dent d1, dm;
      DentFill(sp, u, bb.c + dc, bb.R, phi1, d1, &P1, i, &q.o1);
      DentFill(sp, u, bb.c + dc * 0.5, bb.R, phm, dm, &Pm, i, &q.om);
      const V3 Gc = q.om.G;
      const double Gn = q.om.Gfree, Gca[3] = { Gc.x, Gc.y, Gc.z }, gCa[3] = { dm.gC.x, dm.gC.y, dm.gC.z }, tv[3] = { sp.t.x, sp.t.y, sp.t.z }, uv[3] = { sp.up.x, sp.up.y, sp.up.z };
      double dTm[MAXNX];
      for (int v = 0; v < nv; v++)
         dTm[v] = Tm > 0.0 ? 0.5 * sp.k * Pm.g[v] : 0.0;
      // Hunt-Crossley on the stretch: feS = Tm max(-(G.gC) / (gC.gC), 0) (decision 4), on the dent's exact difference closed along the move
      q.lossS = 0.0;
      const double num = -Gc.Dot(dm.gC), den = dm.gC.Dot(dm.gC), sv = den > 0.0 ? std::max(num / den, 0.0) : 0.0, feS = Tm * sv;
      if (stretchLaw.alpha > 0.0 && feS > 0.0)
      {
         const double dD = d1.D - q.o0.D;
         double gD[MAXNX] = {}, g1D[MAXNX] = {}, Wi[MAXNX] = {}, dn1 = 0.0, gdd = 0.0;
         const V3 gDm = dm.gR - dm.gC, gD1 = d1.gR - d1.gC;
         for (int a = 0; a < 3; a++)
         {
            gD[b3 + a] = Cmp(gDm, a);
            g1D[b3 + a] = Cmp(gD1, a);
            Wi[b3 + a] = 1.0;
         }
         gD[ip] = -dm.cenP;
         g1D[ip] = -d1.cenP;
         Wi[ip] = kArm * kArm;
         for (int v = 0; v < nv; v++)
         {
            dn1 += Wi[v] * dv[v] * dv[v];
            gdd += gD[v] * dv[v];
         }
         const double rsD = dn1 > 1e-24 ? (dD - gdd) / dn1 : 0.0;
         const double cD = stretchLaw.DampC(dm.Deff, feS), fr = cD * dD / h, fS = std::max(fr, -feS);
         double gDd[MAXNX];
         for (int v = 0; v < nv; v++)
            gDd[v] = gD[v] + Wi[v] * dv[v] * rsD;
         F[i] = F[i] - V3(gDd[b3], gDd[b3 + 1], gDd[b3 + 2]) * fS;
         tauCord -= gDd[ip] * fS;
         q.lossS = fS * dD;
         if (J)
         {
            // D = Rs - cen: its second slopes at mid (ball i and phi), and cen's rows of ball i
            double HD[MAXNX][MAXNX] = {}, HC3[3][MAXNX] = {};
            for (int a = 0; a < 3; a++)
            {
               for (int c = 0; c < 3; c++)
               {
                  HD[b3 + a][b3 + c] = -dm.Cxx[a][c] + dm.Rzz * uv[a] * uv[c];
                  HC3[a][b3 + c] = dm.Cxx[a][c];
               }
               HD[b3 + a][ip] = HD[ip][b3 + a] = -dm.Cxp[a];
               HC3[a][ip] = dm.Cxp[a];
            }
            HD[ip][ip] = -dm.cpp;
            const bool held = fr < -feS;
            double dfS[MAXNX], drsD[MAXNX];
            for (int v = 0; v < nv; v++)
            {
               double dnum = 0.0, dden = 0.0, hd = 0.0;
               for (int a = 0; a < 3; a++)
               {
                  dnum += -0.5 * (Pm.H[b3 + a][v] * gCa[a] + HC3[a][v] * Gca[a]);
                  dden += HC3[a][v] * gCa[a];
               }
               const double dsv = num / den > 0.0 ? (dnum * den - num * dden) / (den * den) : 0.0, dfeS = sv * dTm[v] + Tm * dsv;
               dfS[v] = held ? -dfeS : 1.5 * stretchLaw.alpha * dD / h * dfeS + cD / h * g1D[v];
               for (int c = 0; c < nv; c++)
                  hd += HD[v][c] * dv[c];
               drsD[v] = dn1 > 1e-24 ? (g1D[v] - gD[v] - 0.5 * hd - 2.0 * rsD * Wi[v] * dv[v]) / dn1 : 0.0;
            }
            for (int r = 0; r < nv; r++)
            {
               const int ur = Col(LofV(r));
               if (ur < 0)
                  continue;
               for (int c = 0; c < nv; c++)
               {
                  const int uc = Col(LofV(c));
                  if (uc < 0)
                     continue;
                  const double dg = 0.5 * HD[r][c] + (r == c ? Wi[r] * rsD : 0.0) + Wi[r] * dv[r] * drsD[c];
                  J[ur][uc] += h * (dg * fS + gDd[r] * dfS[c]);
               }
            }
         }
      }
      // the grip: limit mu Tm |G| (decision 5), axes t and n x t (decision 3)
      if (gripInStep)
         q.f = grip ? mu * Tm * Gn : 0.0;
      q.xiT1 = q.xiB1 = 0.0;
      q.lossTw = 0.0;
      if (q.f > 0.0 && (q.om.in || q.o1.in))   // on the band: its circle in the path at mid or end
      {
         const V3 &tt = sp.t;
         const double Rc = bb.R + rc;
         const V3 s0 = q.o0.n + q.o1.n;
         const double nlen = s0.Length();
         const V3 nm = nlen > 1e-9 ? s0 * (1.0 / nlen) : q.o1.n;
         // n1 = (-Rs e - dz up) / Rc at the end: its slopes in the ball's x, y, z (k 0-2) and the plate's angle (k 3) (check.py nvec; e moves only behind an end)
         V3 dnm[4], dbm[4], dRn[4];
         double dupB[4];
         for (int k = 0; k < 4; k++)
         {
            V3 dn1v;
            if (d1.Rs > 0.0)
               dn1v = k < 3 ? (d1.e * -Cmp(d1.gR, k) - V3(d1.dE[0][k], d1.dE[1][k], d1.dE[2][k]) * d1.Rs - sp.up * Cmp(sp.up, k)) * (1.0 / Rc)
                            : V3(d1.dEp[0], d1.dEp[1], d1.dEp[2]) * (-d1.Rs / Rc);
            dnm[k] = nlen > 1e-9 ? (dn1v - nm * nm.Dot(dn1v)) * (1.0 / nlen) : dn1v;
            dbm[k] = dnm[k].Cross(tt);
            dupB[k] = sp.up.Dot(dbm[k]);
            dRn[k] = dnm[k] * bb.R;
         }
         const V3 bm = nm.Cross(tt);
         const double upB = sp.up.Dot(bm);
         const V3 Rn = nm * bb.R;
         const V3 dth = (bb.w + dw * 0.5) * h, cr = dth.Cross(Rn);
         const double spT = cr.Dot(tt), spB = cr.Dot(bm);
         const double St = dc.Dot(tt) + spT, Sb = dc.Dot(sp.up) * upB + spB;
         double fT = 0.0, fB = 0.0;
         Chord(q.kT, q.f, q.xiT, St, fT, q.xiT1, q.pT0, q.pT1);
         Chord(q.kB, q.f, q.xiB, Sb, fB, q.xiB1, q.pB0, q.pB1);
         // the forces' slopes: fT = cTS dSt + cTf df (and B)
         double cTS = ChordDS(q.kT, q.f, q.xiT, St, fT), cBS = ChordDS(q.kB, q.f, q.xiB, Sb, fB);
         double cTf = gripInStep ? ChordDf(q.kT, q.f, q.xiT, St) : 0.0, cBf = gripInStep ? ChordDf(q.kB, q.f, q.xiB, Sb) : 0.0;
         if (twistLoss)
         {
            const double mt = 1.0 / (1.0 / bb.m + bb.R * bb.R / bb.I());
            const auto Damp = [&](const double k, const double xi1, const double S, double &fc, double &cS, double &cf) {
               if (k <= 0.0 || std::fabs(xi1) * k > q.f)
                  return;
               const double cc = tanD * std::sqrt(k * mt), tr = fc + cc * S / h;
               const double fD = std::min(std::max(tr, -q.f), q.f) - fc;
               if (tr > q.f || tr < -q.f)   // (held at the limit: it moves with it)
               {
                  cS = 0.0;
                  cf = tr > q.f ? 1.0 : -1.0;
               }
               else
                  cS += cc / h;
               fc += fD;
               q.lossTw += fD * S;
            };
            Damp(q.kB, q.xiB1, Sb, fB, cBS, cBf);
            if (patchShear)
               Damp(q.kT, q.xiT1, St, fT, cTS, cTf);
         }
         const V3 Fs = (tt * fT + bm * fB) * -1.0;
         F[i] = F[i] - tt * fT - sp.up * (upB * fB);
         M[i] = M[i] + Rn.Cross(Fs);
         if (J)
         {
            double df[MAXNX] = {};
            if (gripInStep && Gn > 0.0)
               for (int v = 0; v < nv; v++)
               {
                  double hg = 0.0;
                  for (int a = 0; a < 3; a++)
                     hg += Pm.H[b3 + a][v] * Gca[a];
                  df[v] = mu * (Gn * dTm[v] + Tm * 0.5 * hg / Gn);
               }
            const V3 tw = Rn.Cross(tt) * (0.5 * h), bw = Rn.Cross(bm) * (0.5 * h);
            double nT[4], nB[4];   // St's and Sb's slopes through n
            for (int k = 0; k < 4; k++)
            {
               nT[k] = dth.Cross(dRn[k]).Dot(tt);
               nB[k] = dc.Dot(sp.up) * dupB[k] + dth.Cross(dRn[k]).Dot(bm) + cr.Dot(dbm[k]);
            }
            const double dSt[6] = { tt.x + nT[0], tt.y + nT[1], tt.z + nT[2], tw.x, tw.y, tw.z };
            const double dSb[6] = { sp.up.x * upB + nB[0], sp.up.y * upB + nB[1], sp.up.z * upB + nB[2], bw.x, bw.y, bw.z };
            double dT[6 * bandpd::MAXBALL + 1] = {}, dB[6 * bandpd::MAXBALL + 1] = {};
            for (int a = 0; a < 6; a++)
            {
               dT[6 * i + a] += cTS * dSt[a];
               dB[6 * i + a] += cBS * dSb[a];
            }
            dT[6 * nb] += cTS * nT[3];
            dB[6 * nb] += cBS * nB[3];
            for (int v = 0; v < nv; v++)
            {
               dT[LofV(v)] += cTf * df[v];
               dB[LofV(v)] += cBf * df[v];
            }
            for (int l = 0; l < nl; l++)
            {
               const int uc = Col(l), kn = l >= 6 * i && l < 6 * i + 3 ? l - 6 * i : l == 6 * nb ? 3 : -1;   // kn: n moves with this unknown
               if (uc < 0 || (dT[l] == 0.0 && dB[l] == 0.0 && kn < 0))
                  continue;
               V3 dF = (tt * dT[l] + sp.up * (upB * dB[l])) * -1.0, dFs = (tt * dT[l] + bm * dB[l]) * -1.0;
               if (kn >= 0)
               {
                  dF = dF - sp.up * (fB * dupB[kn]);
                  dFs = dFs - dbm[kn] * fB;
               }
               V3 dM = Rn.Cross(dFs);
               if (kn >= 0)
                  dM = dM + dRn[kn].Cross(Fs);
               J[6 * i + 0][uc] += -h * dF.x;
               J[6 * i + 1][uc] += -h * dF.y;
               J[6 * i + 2][uc] += -h * dF.z;
               J[6 * i + 3][uc] += -h * dM.x;
               J[6 * i + 4][uc] += -h * dM.y;
               J[6 * i + 5][uc] += -h * dM.z;
            }
         }
      }
      else
      {
         q.pT0 = q.pT1 = q.pB0 = q.pB1 = 0.0;
      }
   }
   return true;
}
}

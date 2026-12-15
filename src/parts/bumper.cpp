// license:GPLv3+

#include "core/stdafx.h"
#include "bumper.h"

#include "core/VPApp.h"
#include "math/matrix.h"
#include "meshes/bumperBaseMesh.h"
#include "meshes/bumperCapMesh.h"
#include "meshes/bumperRingMesh.h"
#include "meshes/bumperSocketMesh.h"
#include "physics/collideex.h"
#include "physics/PhysicsEngine.h"
#include "physics/contactparthost.h"
#include "physics/contactbumperpart.h"
#include "physics/contactpartsini.h"
#include "physics/contactsystem.h"
#include "physics/contactsettings.h"
#include "physics/contactsurfacehost.h"
#include "ui/live/LiveUI.h"
#include "renderer/IndexBuffer.h"
#include "renderer/RenderDevice.h"
#include "renderer/Renderer.h"
#include "renderer/Shader.h"
#include "renderer/trace.h"
#include "renderer/VertexBuffer.h"
#include "utils/objloader.h"

Bumper::~Bumper()
{
   assert(m_renderer == nullptr);
}

Bumper *Bumper::CopyForPlay() const
{
   STANDARD_EDITABLE_COPY_FOR_PLAY_IMPL(Bumper)
   return dst;
}

HRESULT Bumper::Init(const float x, const float y, const bool fromMouseClick, const bool forPlay)
{
   SetDefaults(fromMouseClick);
   m_d.m_vCenter.x = x;
   m_d.m_vCenter.y = y;
   return S_OK;
}

#define LinkProp(field, prop) field = fromMouseClick ? g_settingsService.GetAppSettings().GetDefaultPropsBumper_##prop() : Settings::GetDefaultPropsBumper_##prop##_Default()
void Bumper::SetDefaults(const bool fromMouseClick)
{
   LinkProp(m_d.m_radius, Radius);
   LinkProp(m_d.m_heightScale, HeightScale);
   LinkProp(m_d.m_ringSpeed, RingSpeed);
   LinkProp(m_d.m_orientation, Orientation);
   LinkProp(m_d.m_threshold, Threshold);
   LinkProp(m_d.m_capVisible, CapVisible);
   LinkProp(m_d.m_baseVisible, BaseVisible);
   LinkProp(m_d.m_hitEvent, HasHitEvent);
   LinkProp(m_d.m_collidable, Collidable);
   LinkProp(m_d.m_szSurface, Surface);
   LinkProp(m_d.m_reflectionEnabled, ReflectionEnabled);
   LinkProp(m_timerEnabled, TimerEnabled);
   LinkProp(m_timerInterval, TimerInterval);
   m_ringAnimate = false;
   m_d.m_ringDropOffset = 0.0f;
   SetDefaultPhysics(fromMouseClick);
}

void Bumper::SetDefaultPhysics(const bool fromMouseClick)
{
   LinkProp(m_d.m_force, Force);
   LinkProp(m_d.m_scatter, Scatter);
}
#undef LinkProp

void Bumper::WriteRegDefaults()
{
#define LinkProp(field, prop) g_settingsService.GetAppSettings().SetDefaultPropsBumper_##prop(field, false)
   LinkProp(m_d.m_radius, Radius);
   LinkProp(m_d.m_heightScale, HeightScale);
   LinkProp(m_d.m_ringSpeed, RingSpeed);
   LinkProp(m_d.m_orientation, Orientation);
   LinkProp(m_d.m_threshold, Threshold);
   LinkProp(m_d.m_capVisible, CapVisible);
   LinkProp(m_d.m_baseVisible, BaseVisible);
   LinkProp(m_d.m_hitEvent, HasHitEvent);
   LinkProp(m_d.m_collidable, Collidable);
   LinkProp(m_d.m_szSurface, Surface);
   LinkProp(m_d.m_force, Force);
   LinkProp(m_d.m_scatter, Scatter);
   LinkProp(m_d.m_reflectionEnabled, ReflectionEnabled);
   LinkProp(m_timerEnabled, TimerEnabled);
   LinkProp(m_timerInterval, TimerInterval);
#undef LinkProp
}

STDMETHODIMP Bumper::InterfaceSupportsErrorInfo(REFIID riid)
{
   static const IID* arr[] =
   {
      &IID_IBumper,
   };

   for (size_t i = 0; i < std::size(arr); i++)
      if (InlineIsEqualGUID(*arr[i], riid))
         return S_OK;

   return S_FALSE;
}

#pragma region Physics

namespace
{
   // The table side of the jet bumper's moving part (JetBumper::EnginePart, contactbumperpart.h; UnifiedContactDesign.txt 12.5): the pose for the script and the renderer,
   // the detectors, and the part's events as the bumper's script events
   class BumperPartAdapter final : public PartAdapter
   {
   public:
      BumperPartAdapter(Bumper *bumper, JetBumper::EnginePart *model, const std::string &name, const std::string &note) : m_bumper(bumper), m_model(model), m_name(name), m_note(note) {}
      ~BumperPartAdapter() override { PLOGI << "Group step: energy steps alone, table end: " << m_name << " " << m_esSeen; }

      void Publish() override
      {
         m_model->Collect();
         m_model->bookMs = (int)g_pplayer->m_time_msec;
         const BumperGroup::Part &b = m_model->gp;
         constexpr double U = ContactSystem::kMetresPerUnit;
         // the skirt's two angles (massless, 2.2R: about its top centre, no drop, its flat bottom held at zRest; BumperGroup::Part::TiltAngles), the ring, the follower
         double ax, ay;
         b.TiltAngles(ax, ay);
         m_bumper->SetPhysicalPose((float)(ax / JetBumper::DEG), (float)(ay / JetBumper::DEG), (float)(-b.dr / U), 0.0f, (float)(b.cfg.zRest / U), (float)(b.FollowerD() / U), b.closed, (float)b.iCoil);
         // VPX_BUMPER_TRACE=<file> (a diagnostic, read once): one row per cycle for every bumper that is not at rest
         static FILE *const trace = []() -> FILE * {
            const char *const e = getenv("VPX_BUMPER_TRACE");
            FILE *const f = e != nullptr && *e ? fopen(e, "w") : nullptr;
            if (f != nullptr)
               fprintf(f, "t_ms,bumper,skirtZ_mm,rotX_deg,rotY_deg,follower_mm,dr_mm,vr,ringStop,i_A,closed,pulse,closures,steppedUs,coilJ,ringStopJ,failedAlone,sEnter,sLeave\n");
            return f;
         }();
         if (trace != nullptr && !m_model->Sleeping())
         {
            fprintf(trace, "%d,%s,%.5f,%.4f,%.4f,%.5f,%.5f,%.5f,%d,%.4f,%d,%d,%d,%.2f,%.6f,%.6f,%ld,%ld,%ld\n", m_model->bookMs, m_name.c_str(), b.cfg.zRest * 1e3, b.thx / JetBumper::DEG, b.thy / JetBumper::DEG, b.FollowerD() * 1e3, b.dr * 1e3, b.vr, b.ringStop, b.iCoil, b.closed ? 1 : 0, b.pulseActive ? 1 : 0, b.closures, m_model->steppedS * 1e6, b.bk.coilJ, b.bk.ringStopJ, m_model->failedSteps, b.sEnter, b.sLeave);
            fflush(trace);
         }
         // what the table asks for and this model does not have, once on screen (rule 8; the log has it from the load)
         if (!m_note.empty() && g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
         {
            g_pplayer->m_liveUI->PushNotification(m_note, 8000);
            m_note.clear();
         }
         // detector (rule 8): a step of the part alone was taken on energy (no ball: nothing but the part in the group)
         if (m_model->energySteps > m_esSeen)
         {
            m_esSeen = m_model->energySteps;
            if (m_esLines < 5)
            {
               m_esLines++;
               PLOGW << "Group step: energy step alone, part " << m_name << ", balls 0, t=" << g_pplayer->m_time_msec << " ms, " << m_esSeen << " so far, why not known for a part alone; " << m_model->StateNote() << ". A net, not expected to fire: keep vpinball.log and report it";
            }
         }
         // detector (rule 8): a step of the part alone could not be solved
         if (m_model->failedSteps > 0 && !m_failShown)
         {
            m_failShown = true;
            const std::string msg = "Bumper " + m_name + ": a step of the part alone could not be solved: the rest of that cycle was lost";
            PLOGW << msg;
            if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
               g_pplayer->m_liveUI->PushNotification(msg, 6000);
         }
         // detector (rule 8): the coil energised for a long time (a skirt held down?)
         if (!m_warned && b.coilOnMaxS * 1000.0 > 500.0)
         {
            m_warned = true;
            const std::string msg = "Bumper " + m_name + ": coil energised for " + std::to_string((int)(b.coilOnMaxS * 1000.0)) + " ms (the skirt held down by a ball? a held drive burns the coil)";
            PLOGW << msg;
            if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
               g_pplayer->m_liveUI->PushNotification(msg, 8000);
         }
      }

      void Fire(const std::vector<ContactMovingPart::Event> &events) override
      {
         for (const ContactMovingPart::Event &e : events)
         {
            switch (e.kind)
            {
            case ContactMovingPart::Event::Hit:   // the switch closed (no speed threshold; Threshold is ignored)
               if (m_bumper->m_d.m_hitEvent)
               {
                  g_pplayer->m_pininput.PlayBumperRumble();
                  m_bumper->FireGroupEvent(DISPID_HitEvents_Hit);
               }
               break;
            case ContactMovingPart::Event::SwitchClosed:
               m_bumper->FireVoidEventParm(DISPID_BumperEvents_Switch, 1);
               break;
            case ContactMovingPart::Event::SwitchOpened:
               m_bumper->FireVoidEventParm(DISPID_BumperEvents_Switch, 0);
               break;
            default:
               break;
            }
         }
      }

   private:
      Bumper *m_bumper;
      JetBumper::EnginePart *m_model;
      std::string m_name, m_note;
      bool m_warned = false, m_failShown = false;
      long m_esSeen = 0;
      int m_esLines = 0;
   };
}

void Bumper::PhysicSetup(PhysicsEngine* physics, const bool isUI)
{
   if (!isUI && GetPartGroup() != nullptr && GetPartGroup()->GetReferenceSpace() != PartGroupData::SpaceReference::SR_PLAYFIELD)
      return;

   const float height = m_ptable->GetSurfaceHeight(m_d.m_szSurface, m_d.m_vCenter.x, m_d.m_vCenter.y);
   const std::filesystem::path ini = ContactHost::IniPathFor(m_ptable->m_filename);
   if (!isUI && ContactSystem::Unified())
   {
      // the physical bumper (docs/unified-physics/JetBumperDesign.txt): no stock collider, no stock ring or skirt animation. A unified table has no other bumper: what would have asked for stock is ignored, and told
      constexpr double U = ContactSystem::kMetresPerUnit;
      JetBumper::Params prm;
      std::string ignored;
      PartsIni::LoadBumper(prm, ini, GetName(), &ignored);
      if (!ignored.empty())
      {
         ignored = "Bumper " + GetName() + ": ignored on a unified table:" + ignored;
         PLOGW << ignored;
      }
      m_bumperModel = std::make_shared<JetBumper::EnginePart>();
      m_bumperModel->Build(prm, RubberContact::V3((double)m_d.m_vCenter.x * U, (double)m_d.m_vCenter.y * U, (double)height * U));
      m_bumperModel->SetCollidable(m_d.m_collidable);
      const float r = (float)(m_bumperModel->Reach() / U);
      const float lo[3] = { m_d.m_vCenter.x - r, m_d.m_vCenter.y - r, height };
      const float hi[3] = { m_d.m_vCenter.x + r, m_d.m_vCenter.y + r, height + (float)(0.06 / U) };
      const RubberObjectSettings hs = ContactHost::PartPlaceholderSettings();   // (a moving part's contact law and step are its own, on the group step: a placeholder set, contacthost.h)
      m_partHost = new ContactPartHost(this, m_bumperModel, std::make_unique<BumperPartAdapter>(this, m_bumperModel.get(), GetName(), ignored), hs, ini, GetName(), "bumper", lo, hi);
      m_partHost->m_placeholderSet = true;
      m_partHost->SetHardSurface(0.5, 0.3);
      {
         const JetBumper::Bumper &b = m_bumperModel->gp.cfg;
         PLOGI << "Bumper " << GetName() << ": unified part on the group step (skirt " << b.p.skirtMass * 1e3 << " g, ring assembly " << b.p.ringMass * 1e3 << " g, switch closes at "
               << b.p.switchCloseMm << " mm, drive " << (b.p.mode == JetBumper::DriveMode::Held ? "held" : b.p.mode == JetBumper::DriveMode::External ? "external" : "pulse") << ", pulse " << b.p.pulseMs << " ms, supply " << b.p.coil.vSupply << " V, skirt threshold " << b.p.skirtThresholdN << " N full tilt " << b.p.skirtFullTiltN << " N damping " << b.p.skirtDampingNsPerM << " N s/m"
               << " (tilt weight " << m_bumperModel->gp.TiltInertia() << " kg m^2))";
      }
      m_partHost->m_enabled = m_d.m_collidable;
      physics->AddCollider(m_partHost, isUI);
      {
         // surface bundle D (surface split; runs/2026-12-08-surface-bundle/brief.md D, lead D7): the bumper's own drawn base and cap meshes are static surface hosts read by features like
         // any mesh, made by the drawing's own generators (GenerateBaseMesh, GenerateCapMesh) at the drawing's frame (SetDrawFrame: the one copy of the transform, the physical render
         // radius and the base height): the host is the drawn mesh by construction. One not drawn (its visible flag off) makes none. The model's own centre body read (surface 2) is
         // not engaged. Material: the part's hard surface (elasticity 0.5, friction 0.3, as m_partHost; NOT measured), [Bumper:<name>] surface keys
         SetDrawFrame(prm.skirtOdMm);
         std::vector<Vertex3D_NoTex2> buf;
         const auto meshHost = [&](const char *what, const char *kind, const unsigned int nv, const WORD *idx, const unsigned int ni) {
            std::vector<Vertex3Ds> v(nv);
            float rMax = 0.0f, zLo = FLT_MAX, zHi = -FLT_MAX;
            for (unsigned int i = 0; i < nv; i++)
            {
               v[i] = Vertex3Ds { buf[i].x, buf[i].y, buf[i].z };
               rMax = std::max(rMax, std::hypot(v[i].x - m_d.m_vCenter.x, v[i].y - m_d.m_vCenter.y));
               zLo = std::min(zLo, v[i].z - m_baseHeight);
               zHi = std::max(zHi, v[i].z - m_baseHeight);
            }
            auto faces = std::make_shared<RubberSurface>();
            for (unsigned int t = 0; t + 2 < ni; t += 3)
               faces->Add(v[idx[t]], v[idx[t + 1]], v[idx[t + 2]]);
            const Materials::Row &body = Materials::Get(Materials::BodyPlastic);   // the base and cap meshes: the body_plastic row (materials.h)
            const double kE = body.e, kMu = body.mu;
            RubberObjectSettings rs;
            ContactHost::LoadHardSurfaceSettings(rs, ini, "bumper", GetName(), kE, kMu, Materials::LawEMpa(Materials::BodyPlastic), std::string(), body.tanDelta);
            ContactSurfaceHost *const host = new ContactSurfaceHost(this, faces, rs, ini, GetName() + "." + what, kind);   // (kind: a literal, the host keeps the pointer)
            host->SetHardSurface(kE, kMu, Materials::LawEMpa(Materials::BodyPlastic), std::string(), body.tanDelta);
            host->m_elasticity = (float)kE;
            host->SetFriction((float)kMu);
            host->m_enabled = m_d.m_collidable;
            physics->AddCollider(host, isUI);
            PLOGI << "Bumper " << GetName() << ": static_curves: drawn " << what << " mesh a static host (" << faces->tris.size() << " faces): plan radius up to " << rMax * U * 1e3 << " mm, height "
                  << zLo * U * 1e3 << " .. " << zHi * U * 1e3 << " mm above the surface";
         };
         if (m_d.m_baseVisible)
         {
            buf.resize(bumperBaseNumVertices);
            GenerateBaseMesh(buf.data());
            meshHost("base", "bumper base", bumperBaseNumVertices, bumperBaseIndices, bumperBaseNumIndices);
         }
         if (m_d.m_capVisible)
         {
            buf.resize(bumperCapNumVertices);
            GenerateCapMesh(buf.data());
            meshHost("cap", "bumper cap", bumperCapNumVertices, bumperCapIndices, bumperCapNumIndices);
         }
         if (!m_d.m_baseVisible && !m_d.m_capVisible)
            PLOGI << "Bumper " << GetName() << ": static_curves: base and cap not drawn: no host; the model's centre body is not read";
      }
      return;
   }
   if (isUI)
   {
      HitCircle *const pcircle = new HitCircle(this, m_d.m_vCenter, m_d.m_radius, height, height + m_d.m_heightScale);
      physics->AddCollider(pcircle, isUI);
   }
   else
   {
      BumperHitCircle *const phitcircle = new BumperHitCircle(this, m_d.m_vCenter, m_d.m_radius, height, height + m_d.m_heightScale);
      phitcircle->m_bumperanim_hitEvent = m_d.m_hitEvent;
      phitcircle->m_enabled = m_d.m_collidable;
      phitcircle->m_scatter = ANGTORAD(m_d.m_scatter);
      m_pbumperhitcircle = phitcircle;
      physics->AddCollider(phitcircle, isUI);
   }
}

void Bumper::PhysicRelease(PhysicsEngine* physics, const bool isUI)
{
   if (!isUI)
   {
      m_pbumperhitcircle = nullptr;
      m_partHost = nullptr;   // (owned by the physics engine)
      m_bumperModel = nullptr;
   }
}

#pragma endregion


#pragma region Rendering

void Bumper::SetDrawFrame(const double skirtOdMm)
{
   m_baseHeight = m_ptable->GetSurfaceHeight(m_d.m_szSurface, m_d.m_vCenter.x, m_d.m_vCenter.y);
   m_fullMatrix = Matrix3D::MatrixRotateZ(ANGTORAD(m_d.m_orientation));
   if (skirtOdMm > 0.0)
   {
      m_physRender = true;
      m_renderRadius = (float)(0.5 * skirtOdMm * 1e-3 / 1.2445 / ContactSystem::kMetresPerUnit);
      m_renderHeight = 2.0f * m_renderRadius;
   }
}

void Bumper::RenderSetup(Renderer *renderer)
{
   assert(m_renderer == nullptr);
   m_renderer = renderer;

   // The physical bumper draws the stock meshes at the size the model has: the skirt and ring meshes have their outer radius at 1.2445 of the unit, which is the OD of the model; the
   // skirt's height is scaled so its flat top is skirt_t_inner_mm thick (the mesh's flat top is 0.0566 high); the ring's so that its sloped face rises ring_rise_mm (the mesh's face rises
   // 0.119) with the middle of the face at ring_mid_rest_mm at rest. The base and the cap keep the stock proportions (height scale twice the radius). Ring and skirt then follow the model.
   m_physRender = false;
   m_skirtRestU = 5.0f;
   m_skirtKzU = m_ringMidU = m_ringKzU = 0.0f;
   m_drawRotX = m_drawRotY = m_drawRing = m_drawSkirtDrop = 1e9f;
   {
      const std::filesystem::path ini = ContactHost::IniPathFor(m_ptable->m_filename);
      if (ContactSystem::Unified())
      {
         constexpr double U = ContactSystem::kMetresPerUnit;
         JetBumper::Params prm;
         PartsIni::LoadBumper(prm, ini, GetName());
         SetDrawFrame(prm.skirtOdMm);   // (the physical render radius and height, the turn and the base height: the one copy)
         m_skirtRestU = (float)(prm.skirtClearanceMm * 1e-3 / U);
         m_skirtKzU = (float)(prm.skirtTInnerMm * 1e-3 / 0.0566 / U);
         m_ringMidU = (float)(prm.ringMidRestMm * 1e-3 / U);
         m_ringKzU = (float)(prm.ringRiseMm * 1e-3 / 0.119 / U);
      }
   }

   if (!m_physRender)
      SetDrawFrame(-1.0);   // (the turn and the base height)
   // We always create all render data to support live editor
   //if (m_d.m_baseVisible)
   {
      m_baseTexture.reset(Texture::CreateFromFile(g_app->m_fileLocator.GetAppPath(FileLocator::AppSubFolder::Assets, "BumperBase.webp")));
      std::shared_ptr<IndexBuffer> baseIndexBuffer = std::make_shared<IndexBuffer>(m_renderer->m_renderDevice, bumperBaseNumIndices, bumperBaseIndices);
      std::shared_ptr<VertexBuffer> baseVertexBuffer = std::make_shared<VertexBuffer>(m_renderer->m_renderDevice, bumperBaseNumVertices);
      Vertex3D_NoTex2 *buf;
      baseVertexBuffer->Lock(buf);
      GenerateBaseMesh(buf);
      baseVertexBuffer->Unlock();
      m_baseMeshBuffer = std::make_shared<MeshBuffer>(GetName() + ".Base", baseVertexBuffer, baseIndexBuffer, true);
   }

   //if (m_d.m_skirtVisible)
   {
      m_skirtTexture.reset(Texture::CreateFromFile(g_app->m_fileLocator.GetAppPath(FileLocator::AppSubFolder::Assets, "BumperSkirt.webp")));
      std::shared_ptr<IndexBuffer> socketIndexBuffer = std::make_shared<IndexBuffer>(m_renderer->m_renderDevice, bumperSocketNumIndices, bumperSocketIndices);
      std::shared_ptr<VertexBuffer> socketVertexBuffer = std::make_shared<VertexBuffer>(m_renderer->m_renderDevice, bumperSocketNumVertices, nullptr, true);
      Vertex3D_NoTex2 *buf;
      socketVertexBuffer->Lock(buf);
      GenerateSocketMesh(buf);
      socketVertexBuffer->Unlock();
      m_socketMeshBuffer = std::make_shared<MeshBuffer>(GetName() + ".Socket"s, socketVertexBuffer, socketIndexBuffer, true);
   }

   //if (m_d.m_ringVisible)
   {
      m_ringTexture.reset(Texture::CreateFromFile(g_app->m_fileLocator.GetAppPath(FileLocator::AppSubFolder::Assets, "BumperRing.webp")));
      std::shared_ptr<IndexBuffer> ringIndexBuffer = std::make_shared<IndexBuffer>(m_renderer->m_renderDevice, bumperRingNumIndices, bumperRingIndices);
      std::shared_ptr<VertexBuffer> ringVertexBuffer = std::make_shared<VertexBuffer>(m_renderer->m_renderDevice, bumperRingNumVertices, nullptr, true);
      m_ringVertices = new Vertex3D_NoTex2[bumperRingNumVertices];
      GenerateRingMesh(m_ringVertices);
      Vertex3D_NoTex2 *buf;
      ringVertexBuffer->Lock(buf);
      memcpy(buf, m_ringVertices, bumperRingNumVertices*sizeof(Vertex3D_NoTex2));
      ringVertexBuffer->Unlock();
      m_ringMeshBuffer = std::make_shared<MeshBuffer>(GetName() + ".Ring"s, ringVertexBuffer, ringIndexBuffer, true);
   }

   //if (m_d.m_capVisible)
   {
      m_capTexture.reset(Texture::CreateFromFile(g_app->m_fileLocator.GetAppPath(FileLocator::AppSubFolder::Assets, "BumperCap.webp")));
      std::shared_ptr<IndexBuffer> capIndexBuffer = std::make_shared<IndexBuffer>(m_renderer->m_renderDevice, bumperCapNumIndices, bumperCapIndices);
      std::shared_ptr<VertexBuffer> capVertexBuffer = std::make_shared<VertexBuffer>(m_renderer->m_renderDevice, bumperCapNumVertices);
      Vertex3D_NoTex2 *buf;
      capVertexBuffer->Lock(buf);
      GenerateCapMesh(buf);
      capVertexBuffer->Unlock();
      m_capMeshBuffer = std::make_shared<MeshBuffer>(GetName() + ".Cap"s, capVertexBuffer, capIndexBuffer, true);
   }
}

void Bumper::RenderRelease()
{
   assert(m_renderer != nullptr);
   m_baseMeshBuffer = nullptr;
   m_ringMeshBuffer = nullptr;
   m_capMeshBuffer = nullptr;
   m_socketMeshBuffer = nullptr;
   m_baseEdgeBuffer = nullptr;
   m_ringEdgeBuffer = nullptr;
   m_capEdgeBuffer = nullptr;
   m_socketEdgeBuffer = nullptr;
   delete[] m_ringVertices;
   m_ringVertices = nullptr;
   if (m_baseTexture)
      m_renderer->m_renderDevice->m_texMan.UnloadTexture(m_baseTexture.get());
   m_baseTexture = nullptr;
   if (m_ringTexture)
      m_renderer->m_renderDevice->m_texMan.UnloadTexture(m_ringTexture.get());
   m_ringTexture = nullptr;
   if (m_capTexture)
      m_renderer->m_renderDevice->m_texMan.UnloadTexture(m_capTexture.get());
   m_capTexture = nullptr;
   if (m_skirtTexture)
      m_renderer->m_renderDevice->m_texMan.UnloadTexture(m_skirtTexture.get());
   m_skirtTexture = nullptr;

   m_renderer = nullptr;
}

void Bumper::Render(const unsigned int renderMask)
{
   assert(m_renderer != nullptr);
   assert(!m_desktopBackdrop);
   const bool isStaticOnly = renderMask & Renderer::STATIC_ONLY;
   const bool isDynamicOnly = renderMask & Renderer::DYNAMIC_ONLY;
   const bool isReflectionPass = renderMask & Renderer::REFLECTION_PASS;
   const bool isUIPass = renderMask & Renderer::UI_EDGES || renderMask & Renderer::UI_FILL;
   TRACE_FUNCTION();

   if (isReflectionPass && !m_d.m_reflectionEnabled)
      return;

   // Editor wireframe of a mesh part, from an edge buffer built on first use
   const auto drawEdges = [this](std::shared_ptr<MeshBuffer>& edgeBuffer, const std::shared_ptr<MeshBuffer>& meshBuffer, const WORD* indices, unsigned int numIndices, const Vertex3Ds& pos)
   {
      if (meshBuffer == nullptr)
         return;
      if (edgeBuffer == nullptr)
      {
         vector<unsigned int> edgeIndices(indices, indices + numIndices);
         edgeBuffer = meshBuffer->CreateEdgeMeshBuffer(edgeIndices);
      }
      m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, false, pos, 0.f, edgeBuffer, RenderDevice::LINELIST, 0, edgeBuffer->m_ib->m_count);
   };

   if (m_d.m_baseVisible)
   {
      Vertex3Ds pos(m_d.m_vCenter.x, m_d.m_vCenter.y, m_baseHeight);
      if (isUIPass)
      {
         if (renderMask & Renderer::UI_FILL)
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, true, pos, 0.f, m_baseMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperBaseNumIndices);
         if (renderMask & Renderer::UI_EDGES)
            drawEdges(m_baseEdgeBuffer, m_baseMeshBuffer, bumperBaseIndices, bumperBaseNumIndices, pos);
      }
      else
      {
         const Material *const mat = m_ptable->GetMaterial(m_d.m_szBaseMaterial);
         if ((!mat->m_bOpacityActive && !isDynamicOnly) || (mat->m_bOpacityActive && !isStaticOnly))
         {
            m_renderer->m_renderDevice->ResetRenderState();
            if (mat->m_bOpacityActive)
               m_renderer->m_renderDevice->SetRenderState(RenderState::CULLMODE, RenderState::CULL_NONE);
            m_renderer->m_renderDevice->m_basicShader->SetBasic(mat, m_baseTexture.get());
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, false, pos, 0.f, m_baseMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperBaseNumIndices);
         }
      }
   }

   if (m_d.m_capVisible)
   {
      Vertex3Ds pos(m_d.m_vCenter.x, m_d.m_vCenter.y, m_baseHeight);
      if (isUIPass)
      {
         if (renderMask & Renderer::UI_FILL)
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, true, pos, 0.f, m_capMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperCapNumIndices);
         if (renderMask & Renderer::UI_EDGES)
            drawEdges(m_capEdgeBuffer, m_capMeshBuffer, bumperCapIndices, bumperCapNumIndices, pos);
      }
      else
      {
         const Material *const mat = m_ptable->GetMaterial(m_d.m_szCapMaterial);
         if ((!mat->m_bOpacityActive && !isDynamicOnly) || (mat->m_bOpacityActive && !isStaticOnly))
         {
            m_renderer->m_renderDevice->ResetRenderState();
            if (mat->m_bOpacityActive)
               m_renderer->m_renderDevice->SetRenderState(RenderState::CULLMODE, RenderState::CULL_NONE);
            m_renderer->m_renderDevice->m_basicShader->SetBasic(mat, m_capTexture.get());
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, false, pos, 0.f, m_capMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperCapNumIndices);
         }
      }
   }

   if (m_d.m_ringVisible && !isStaticOnly)
   {
      Vertex3Ds pos(m_d.m_vCenter.x, m_d.m_vCenter.y, m_baseHeight + RingOffsetNow());
      if (isUIPass)
      {
         if (renderMask & Renderer::UI_FILL)
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, true, pos, 0.f, m_ringMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperRingNumIndices);
         if (renderMask & Renderer::UI_EDGES)
            drawEdges(m_ringEdgeBuffer, m_ringMeshBuffer, bumperRingIndices, bumperRingNumIndices, pos);
      }
      else
      {
         Material ringMaterial;
         if (m_d.m_szRingMaterial[0] != '\0')
         {
            ringMaterial = *(m_ptable->GetMaterial(m_d.m_szRingMaterial));
         }
         else
         {
            ringMaterial.m_cBase = 0xFFFFFFFF; //!! set properly
            ringMaterial.m_cGlossy = 0;
            ringMaterial.m_type = Material::MaterialType::METAL;
         }
         m_renderer->m_renderDevice->ResetRenderState();
         m_renderer->m_renderDevice->m_basicShader->SetBasic(&ringMaterial, m_ringTexture.get());
         m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, false, pos, 0.f, m_ringMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperRingNumIndices);
      }
   }

   if (m_d.m_skirtVisible && !isStaticOnly)
   {
      Vertex3Ds pos(m_d.m_vCenter.x, m_d.m_vCenter.y, m_baseHeight + m_skirtRestU);
      if (isUIPass)
      {
         if (renderMask & Renderer::UI_FILL)
            m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, true, pos, 0.f, m_socketMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperSocketNumIndices);
         if (renderMask & Renderer::UI_EDGES)
            drawEdges(m_socketEdgeBuffer, m_socketMeshBuffer, bumperSocketIndices, bumperSocketNumIndices, pos);
      }
      else
      {
         const Material *const mat = m_ptable->GetMaterial(m_d.m_szSkirtMaterial);
         m_renderer->m_renderDevice->ResetRenderState();
         if (mat->m_bOpacityActive)
            m_renderer->m_renderDevice->SetRenderState(RenderState::CULLMODE, RenderState::CULL_NONE);
         m_renderer->m_renderDevice->m_basicShader->SetBasic(mat, m_skirtTexture.get());
         m_renderer->m_renderDevice->DrawMesh(m_renderer->m_renderDevice->m_basicShader, false, pos, 0.f, m_socketMeshBuffer, RenderDevice::TRIANGLELIST, 0, bumperSocketNumIndices);
      }
   }
}

void Bumper::UpdateSkirt(const bool doCalculation)
{
   if (m_socketMeshBuffer == nullptr)
      return;

   constexpr float SKIRT_TILT = 5.0f;

   m_rotx = 0.0f;
   m_roty = 0.0f;

   if (doCalculation)
   {
      const float hitx = m_pbumperhitcircle->m_bumperanim_hitBallPosition.x;
      const float hity = m_pbumperhitcircle->m_bumperanim_hitBallPosition.y;
      float dy = fabsf(hity - m_d.m_vCenter.y);
      if (dy == 0.0f)
         dy = 0.000001f;
      const float dx = fabsf(hitx - m_d.m_vCenter.x);
      const float skirtA = atanf(dx / dy);
      m_rotx = cosf(skirtA)*SKIRT_TILT;
      m_roty = sinf(skirtA)*SKIRT_TILT;
      if (m_d.m_vCenter.y < hity)
         m_rotx = -m_rotx;
      if (m_d.m_vCenter.x > hitx)
         m_roty = -m_roty;
   }

   BuildSkirt(m_rotx, m_roty, 0.0f);
}

// the skirt mesh tilted by rotX / rotY degrees (about the world axes, after the orientation) and moved down by dzU
void Bumper::BuildSkirt(const float rotX, const float rotY, const float dzU)
{
   if (m_socketMeshBuffer == nullptr)
      return;
   const float scalexy = RenderRadius();
   const Matrix3D rMatrix = (Matrix3D::MatrixRotateZ(ANGTORAD(m_d.m_orientation))
                           * Matrix3D::MatrixRotateY(ANGTORAD(rotY)))
                           * Matrix3D::MatrixRotateX(ANGTORAD(rotX));

   // the skirt (massless, JetBumperDesign 2.2R b2-1) turns about its top centre: the mesh's flat top (0.0566 of the mesh, scaled to skirt_t_inner_mm)
   const float pivotU = 0.0566f * m_skirtKzU;
   Vertex3D_NoTex2 *buf;
   m_socketMeshBuffer->m_vb->Lock(buf);
   for (unsigned int i = 0; i < bumperSocketNumVertices; i++)
   {
      Vertex3Ds vert;
      if (m_physRender)   // the model's size first, then the tilt about its top centre (pivotU)
      {
         vert = rMatrix * Vertex3Ds{bumperSocket[i].x*scalexy, bumperSocket[i].y*scalexy, bumperSocket[i].z*m_skirtKzU - pivotU};
         buf[i].x = vert.x + m_d.m_vCenter.x;
         buf[i].y = vert.y + m_d.m_vCenter.y;
         buf[i].z = vert.z + pivotU + (m_baseHeight+m_skirtRestU) + dzU;
      }
      else
      {
         vert = rMatrix * Vertex3Ds{bumperSocket[i].x, bumperSocket[i].y, bumperSocket[i].z};
         buf[i].x = vert.x*scalexy + m_d.m_vCenter.x;
         buf[i].y = vert.y*scalexy + m_d.m_vCenter.y;
         buf[i].z = vert.z*RenderHeight() + (m_baseHeight+m_skirtRestU) + dzU;
      }

      vert = rMatrix.MultiplyVectorNoTranslate(Vertex3Ds{bumperSocket[i].nx, bumperSocket[i].ny, bumperSocket[i].nz});
      buf[i].nx = vert.x;
      buf[i].ny = vert.y;
      buf[i].nz = vert.z;
      buf[i].tu = bumperSocket[i].tu;
      buf[i].tv = bumperSocket[i].tv;
   }
   m_socketMeshBuffer->m_vb->Unlock();
}

void Bumper::ExportMesh(ObjLoader& loader)
{
   const string& name = m_name;

   SetDrawFrame(-1.0);   // (the turn and the base height: the one copy)

   if (m_d.m_baseVisible)
   {
      const string subObjName = name + "Base";
      loader.WriteObjectName(subObjName);

      Vertex3D_NoTex2* base = new Vertex3D_NoTex2[bumperBaseNumVertices];
      GenerateBaseMesh(base);
      loader.WriteVertexInfo(base, bumperBaseNumVertices);
      const Material * const mat = m_ptable->GetMaterial(m_d.m_szBaseMaterial);
      loader.WriteMaterial(m_d.m_szBaseMaterial, string(), mat);
      loader.UseTexture(m_d.m_szBaseMaterial);
      loader.WriteFaceInfoList(bumperBaseIndices, bumperBaseNumIndices);
      loader.UpdateFaceOffset(bumperBaseNumVertices);
      delete[] base;
   }
   if (m_d.m_ringVisible)
   {
      const string subObjName = name + "Ring";
      loader.WriteObjectName(subObjName);

      Vertex3D_NoTex2* const ring = new Vertex3D_NoTex2[bumperRingNumVertices];
      GenerateRingMesh(ring);
      loader.WriteVertexInfo(ring, bumperRingNumVertices);
      loader.WriteFaceInfoList(bumperRingIndices, bumperRingNumIndices);
      loader.UpdateFaceOffset(bumperRingNumVertices);
      delete[] ring;
   }
   if (m_d.m_skirtVisible)
   {
      const string subObjName = name + "Skirt";
      loader.WriteObjectName(subObjName);

      Vertex3D_NoTex2* const socket = new Vertex3D_NoTex2[bumperSocketNumVertices];
      GenerateSocketMesh(socket);
      loader.WriteVertexInfo(socket, bumperSocketNumVertices);
      const Material * const mat = m_ptable->GetMaterial(m_d.m_szSkirtMaterial);
      loader.WriteMaterial(m_d.m_szSkirtMaterial, string(), mat);
      loader.UseTexture(m_d.m_szSkirtMaterial);
      loader.WriteFaceInfoList(bumperSocketIndices, bumperSocketNumIndices);
      loader.UpdateFaceOffset(bumperSocketNumVertices);
      delete[] socket;
   }
   if (m_d.m_capVisible)
   {
      const string subObjName = name + "Cap";
      loader.WriteObjectName(subObjName);

      Vertex3D_NoTex2* const cap = new Vertex3D_NoTex2[bumperCapNumVertices];
      GenerateCapMesh(cap);
      loader.WriteVertexInfo(cap, bumperCapNumVertices);
      const Material * const mat = m_ptable->GetMaterial(m_d.m_szCapMaterial);
      loader.WriteMaterial(m_d.m_szCapMaterial, string(), mat);
      loader.UseTexture(m_d.m_szCapMaterial);
      loader.WriteFaceInfoList(bumperCapIndices, bumperCapNumIndices);
      loader.UpdateFaceOffset(bumperCapNumVertices);
      delete[] cap;
   }
}

// Ported at: VisualPinball.Engine/VPT/Bumper/BumperMeshGenerator.cs

void Bumper::GenerateBaseMesh(Vertex3D_NoTex2 *buf) const
{
   const float scalexy = RenderRadius();
   for (unsigned int i = 0; i < bumperBaseNumVertices; i++)
   {
      Vertex3Ds vert = m_fullMatrix * Vertex3Ds{bumperBase[i].x, bumperBase[i].y, bumperBase[i].z};
      buf[i].x = vert.x*scalexy + m_d.m_vCenter.x;
      buf[i].y = vert.y*scalexy + m_d.m_vCenter.y;
      buf[i].z = vert.z*RenderHeight() + m_baseHeight;

      vert = Vertex3Ds(bumperBase[i].nx, bumperBase[i].ny, bumperBase[i].nz);
      vert = m_fullMatrix.MultiplyVectorNoTranslate(vert);
      buf[i].nx = vert.x;
      buf[i].ny = vert.y;
      buf[i].nz = vert.z;
      buf[i].tu = bumperBase[i].tu;
      buf[i].tv = bumperBase[i].tv;
   }
}

void Bumper::GenerateSocketMesh(Vertex3D_NoTex2 *buf) const
{
   const float scalexy = RenderRadius();

   for (unsigned int i = 0; i < bumperSocketNumVertices; i++)
   {
      Vertex3Ds vert = m_fullMatrix * Vertex3Ds{bumperSocket[i].x, bumperSocket[i].y, bumperSocket[i].z};
      buf[i].x = vert.x*scalexy + m_d.m_vCenter.x;
      buf[i].y = vert.y*scalexy + m_d.m_vCenter.y;
      buf[i].z = vert.z*(m_physRender ? m_skirtKzU : RenderHeight()) + (m_baseHeight+m_skirtRestU);

      vert = Vertex3Ds(bumperSocket[i].nx, bumperSocket[i].ny, bumperSocket[i].nz);
      vert = m_fullMatrix.MultiplyVectorNoTranslate(vert);
      buf[i].nx = vert.x;
      buf[i].ny = vert.y;
      buf[i].nz = vert.z;
      buf[i].tu = bumperSocket[i].tu;
      buf[i].tv = bumperSocket[i].tv;
   }
}

void Bumper::GenerateRingMesh(Vertex3D_NoTex2 *buf) const
{
   const float scalexy = RenderRadius();

   for (unsigned int i = 0; i < bumperRingNumVertices; i++)
   {
      Vertex3Ds vert = m_fullMatrix * Vertex3Ds{bumperRing[i].x, bumperRing[i].y, bumperRing[i].z};
      buf[i].x = vert.x*scalexy + m_d.m_vCenter.x;
      buf[i].y = vert.y*scalexy + m_d.m_vCenter.y;
      buf[i].z = m_physRender ? m_baseHeight + m_ringMidU + (vert.z - 0.6855f)*m_ringKzU : vert.z*RenderHeight() + m_baseHeight;   // physical: the middle of the sloped face (mesh z 0.6855) at ring_mid_rest_mm

      vert = Vertex3Ds(bumperRing[i].nx, bumperRing[i].ny, bumperRing[i].nz);
      vert = m_fullMatrix.MultiplyVectorNoTranslate(vert);
      buf[i].nx = vert.x;
      buf[i].ny = vert.y;
      buf[i].nz = vert.z;
      buf[i].tu = bumperRing[i].tu;
      buf[i].tv = bumperRing[i].tv;
   }
}

void Bumper::GenerateCapMesh(Vertex3D_NoTex2 *buf) const
{
   const float scalexy = RenderRadius()*2.0f;

   for (unsigned int i = 0; i < bumperCapNumVertices; i++)
   {
      Vertex3Ds vert = m_fullMatrix * Vertex3Ds{bumperCap[i].x, bumperCap[i].y, bumperCap[i].z};
      buf[i].x = vert.x*scalexy + m_d.m_vCenter.x;
      buf[i].y = vert.y*scalexy + m_d.m_vCenter.y;
      buf[i].z = vert.z*RenderHeight() + (RenderHeight() + m_baseHeight);

      vert = Vertex3Ds(bumperCap[i].nx, bumperCap[i].ny, bumperCap[i].nz);
      vert = m_fullMatrix.MultiplyVectorNoTranslate(vert);
      buf[i].nx = vert.x;
      buf[i].ny = vert.y;
      buf[i].nz = vert.z;
      buf[i].tu = bumperCap[i].tu;
      buf[i].tv = bumperCap[i].tv;
   }
}

float Bumper::RingOffsetNow() const
{
   if (m_partHost != nullptr)
      return m_physRing;
   return m_pbumperhitcircle != nullptr ? m_pbumperhitcircle->m_bumperanim_ringAnimOffset : 0.0f;
}

void Bumper::SetPhysicalPose(const float rotX, const float rotY, const float ringOffsetU, const float skirtDropU, const float skirtZU, const float spoonDropU, const bool switchClosed, const float coilA)
{
   m_physRotX = rotX;
   m_physRotY = rotY;
   m_physRing = ringOffsetU;
   m_physSkirtDrop = skirtDropU;
   m_physSkirtZ = skirtZU;
   m_physSpoon = spoonDropU;
   m_physSwitch = switchClosed;
   m_physCoil = coilA;
}

// the physical bumper's meshes follow the model: the ring (vertices moved), the skirt (tilted and lowered)
void Bumper::UpdateAnimationPhysical()
{
   bool changed = false;
   const float ring = m_physRing;
   if (m_ringMeshBuffer && m_ringVertices != nullptr && ring != m_drawRing)
   {
      m_drawRing = ring;
      Vertex3D_NoTex2 *buf;
      m_ringMeshBuffer->m_vb->Lock(buf);
      for (unsigned int i = 0; i < bumperRingNumVertices; i++)
      {
         buf[i] = m_ringVertices[i];
         buf[i].z = m_ringVertices[i].z + ring;
      }
      m_ringMeshBuffer->m_vb->Unlock();
      changed = true;
   }
   const float rx = m_enableSkirtAnimation ? m_physRotX : 0.0f, ry = m_enableSkirtAnimation ? m_physRotY : 0.0f, dz = m_enableSkirtAnimation ? m_physSkirtDrop : 0.0f;
   if (m_socketMeshBuffer && (rx != m_drawRotX || ry != m_drawRotY || dz != m_drawSkirtDrop))
   {
      m_drawRotX = rx;
      m_drawRotY = ry;
      m_drawSkirtDrop = dz;
      m_rotx = m_physRotX;
      m_roty = m_physRotY;
      BuildSkirt(rx, ry, dz);
      changed = true;
   }
   if (changed)
      FireGroupEvent(DISPID_AnimateEvents_Animate);
}

void Bumper::UpdateAnimation(const float diff_time_msec)
{
   if (m_partHost != nullptr)
   {
      UpdateAnimationPhysical();
      return;
   }
   if (m_pbumperhitcircle->m_bumperanim_hitEvent)
      g_pplayer->m_pininput.PlayBumperRumble();

   const int state = m_pbumperhitcircle->m_bumperanim_hitEvent ? 1 : 0; // 0 = not hit, 1 = hit
   m_pbumperhitcircle->m_bumperanim_hitEvent = false;

   // Ring animation
   {
      const float limit = m_d.m_ringDropOffset + (m_d.m_heightScale * 0.5f);

      if (state == 1)
      {
         m_ringAnimate = true;
         m_ringDown = true;
      }

      if (m_ringAnimate)
      {
         float step = m_d.m_ringSpeed;
         if (m_ringDown)
              step = -step;
         const float old_bumperanim_ringAnimOffset = m_pbumperhitcircle->m_bumperanim_ringAnimOffset;
         m_pbumperhitcircle->m_bumperanim_ringAnimOffset += step * diff_time_msec;
         if (m_ringDown)
         {
              if (m_pbumperhitcircle->m_bumperanim_ringAnimOffset <= -limit)
              {
                  m_pbumperhitcircle->m_bumperanim_ringAnimOffset = -limit;
                  m_ringDown = false;
              }
         }
         else
         {
              if (m_pbumperhitcircle->m_bumperanim_ringAnimOffset >= 0.0f)
              {
                  m_pbumperhitcircle->m_bumperanim_ringAnimOffset = 0.0f;
                  m_ringAnimate = false;
              }
         }
         if (m_ringMeshBuffer && (old_bumperanim_ringAnimOffset != m_pbumperhitcircle->m_bumperanim_ringAnimOffset))
         {
            //TODO update Worldmatrix instead.
            Vertex3D_NoTex2 *buf;
            m_ringMeshBuffer->m_vb->Lock(buf);
            for (unsigned int i = 0; i < bumperRingNumVertices; i++)
            {
               buf[i].x = m_ringVertices[i].x;
               buf[i].y = m_ringVertices[i].y;
               buf[i].z = m_ringVertices[i].z + m_pbumperhitcircle->m_bumperanim_ringAnimOffset;
               buf[i].nx = m_ringVertices[i].nx;
               buf[i].ny = m_ringVertices[i].ny;
               buf[i].nz = m_ringVertices[i].nz;
               buf[i].tu = m_ringVertices[i].tu;
               buf[i].tv = m_ringVertices[i].tv;
            }
            m_ringMeshBuffer->m_vb->Unlock();
         }

         FireGroupEvent(DISPID_AnimateEvents_Animate);
      }
   }

   // Skirt animation
   {
      if (m_enableSkirtAnimation)
      {
         if (state == 1)
         {
              m_doSkirtAnimation = true;
              UpdateSkirt(true);
              m_skirtCounter = 0.0f;
         }
         if (m_doSkirtAnimation)
         {
              m_skirtCounter += /*1.0f**/ diff_time_msec;
              if (m_skirtCounter > 160.0f)
              {
                  m_doSkirtAnimation = false;
                  UpdateSkirt(false);
              }
              FireGroupEvent(DISPID_AnimateEvents_Animate);
         }
      }
      else if (m_updateSkirt) // do a single update if the animation was turned off via script
      {
         m_updateSkirt = false;
         UpdateSkirt(false);
         FireGroupEvent(DISPID_AnimateEvents_Animate);
      }
   }
}

#pragma endregion


void Bumper::Translate(const Vertex2D &offset)
{
   m_d.m_vCenter.x += offset.x;
   m_d.m_vCenter.y += offset.y;
}

Vertex2D Bumper::GetCenter() const
{
   return m_d.m_vCenter;
}

void Bumper::Save(IObjectWriter& writer, const bool saveForUndo)
{
   writer.WriteVector2(FID(VCEN), m_d.m_vCenter);
   writer.WriteFloat(FID(RADI), m_d.m_radius);
   writer.WriteBool(FID(TMON), m_timerEnabled);
   writer.WriteInt(FID(TMIN), m_timerInterval);
   writer.WriteFloat(FID(THRS), m_d.m_threshold);
   writer.WriteFloat(FID(FORC), m_d.m_force);
   writer.WriteFloat(FID(BSCT), m_d.m_scatter);
   writer.WriteFloat(FID(HISC), m_d.m_heightScale);
   writer.WriteFloat(FID(RISP), m_d.m_ringSpeed);
   writer.WriteFloat(FID(ORIN), m_d.m_orientation);
   writer.WriteFloat(FID(RDLI), m_d.m_ringDropOffset);
   writer.WriteString(FID(MATR), m_d.m_szCapMaterial);
   writer.WriteString(FID(BAMA), m_d.m_szBaseMaterial);
   writer.WriteString(FID(SKMA), m_d.m_szSkirtMaterial);
   writer.WriteString(FID(RIMA), m_d.m_szRingMaterial);
   writer.WriteString(FID(SURF), m_d.m_szSurface);
   writer.WriteWideString(FID(NAME), MakeWString(m_name));

   writer.WriteBool(FID(CAVI), m_d.m_capVisible);
   writer.WriteBool(FID(BSVS), m_d.m_baseVisible);
   writer.WriteBool(FID(RIVS), m_d.m_ringVisible);
   writer.WriteBool(FID(SKVS), m_d.m_skirtVisible);
   writer.WriteBool(FID(HAHE), m_d.m_hitEvent);
   writer.WriteBool(FID(COLI), m_d.m_collidable);
   writer.WriteBool(FID(REEN), m_d.m_reflectionEnabled);

   SaveSharedEditableFields(writer);

   writer.EndObject();
}


void Bumper::Load(IObjectReader& reader)
{
   SetDefaults(false);
   reader.AsObject(
      [this](int tag, IObjectReader& reader)
      {
         switch (tag)
         {
         case FID(PIID): reader.AsInt(); break;
         case FID(VCEN): m_d.m_vCenter = reader.AsVector2(); break;
         case FID(RADI): m_d.m_radius = reader.AsFloat(); break;
         case FID(MATR): m_d.m_szCapMaterial = reader.AsString(); break;
         case FID(RIMA): m_d.m_szRingMaterial = reader.AsString(); break;
         case FID(BAMA): m_d.m_szBaseMaterial = reader.AsString(); break;
         case FID(SKMA): m_d.m_szSkirtMaterial = reader.AsString(); break;
         case FID(TMON): m_timerEnabled = reader.AsBool(); break;
         case FID(TMIN): m_timerInterval = reader.AsInt(); break;
         case FID(THRS): m_d.m_threshold = reader.AsFloat(); break;
         case FID(FORC): m_d.m_force = reader.AsFloat(); break;
         case FID(BSCT): m_d.m_scatter = reader.AsFloat(); break;
         case FID(HISC): m_d.m_heightScale = reader.AsFloat(); break;
         case FID(RISP): m_d.m_ringSpeed = reader.AsFloat(); break;
         case FID(ORIN): m_d.m_orientation = reader.AsFloat(); break;
         case FID(RDLI): m_d.m_ringDropOffset = reader.AsFloat(); break;
         case FID(SURF): m_d.m_szSurface = reader.AsString(); break;
         case FID(NAME): m_name = MakeString(reader.AsWideString()); break;
         case FID(BVIS):
         {
            // backwards compatibility when loading old VP9 tables
            bool value;
            value = reader.AsBool();
            m_d.m_capVisible = value;
            m_d.m_baseVisible = value;
            m_d.m_ringVisible = value;
            m_d.m_skirtVisible = value;
            break;
         }
         case FID(CAVI): m_d.m_capVisible = reader.AsBool(); break;
         case FID(HAHE): m_d.m_hitEvent = reader.AsBool(); break;
         case FID(COLI): m_d.m_collidable = reader.AsBool(); break;
         case FID(BSVS):
         {
            m_d.m_baseVisible = reader.AsBool();
            // backwards compatibilty with pre 10.2 tables
            m_d.m_ringVisible = m_d.m_baseVisible;
            m_d.m_skirtVisible = m_d.m_baseVisible;
            break;
         }
         case FID(RIVS): m_d.m_ringVisible = reader.AsBool(); break;
         case FID(SKVS): m_d.m_skirtVisible = reader.AsBool(); break;
         case FID(REEN): m_d.m_reflectionEnabled = reader.AsBool(); break;
         default: LoadSharedEditableField(tag, reader); break;
         }
         return true;
      });
}

STDMETHODIMP Bumper::get_Radius(float *pVal)
{
   *pVal = m_d.m_radius;
   return S_OK;
}

STDMETHODIMP Bumper::put_Radius(float newVal)
{
   m_d.m_radius = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_Force(float *pVal)
{
   *pVal = m_d.m_force;
   return S_OK;
}

STDMETHODIMP Bumper::put_Force(float newVal)
{
   m_d.m_force = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_Scatter(float *pVal)
{
   *pVal = m_d.m_scatter;
   return S_OK;
}

STDMETHODIMP Bumper::put_Scatter(float newVal)
{
   /*if (m_pbumperhitcircle)
     m_pbumperhitcircle->m_scatter = ANGTORAD(m_d.m_scatter);
   else*/
     m_d.m_scatter = newVal;

   return S_OK;
}

STDMETHODIMP Bumper::get_HeightScale(float *pVal)
{
   *pVal = m_d.m_heightScale;
   return S_OK;
}

STDMETHODIMP Bumper::put_HeightScale(float newVal)
{
   m_d.m_heightScale = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_RingSpeed(float *pVal)
{
   *pVal = m_d.m_ringSpeed;
   return S_OK;
}

STDMETHODIMP Bumper::put_RingSpeed(float newVal)
{
   m_d.m_ringSpeed = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_RingDropOffset(float *pVal)
{
   *pVal = m_d.m_ringDropOffset;
   return S_OK;
}

STDMETHODIMP Bumper::put_RingDropOffset(float newVal)
{
   m_d.m_ringDropOffset = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_CurrentRingOffset(float *pVal)
{
   *pVal = m_partHost != nullptr ? m_physRing : (m_pbumperhitcircle != nullptr ? m_pbumperhitcircle->m_bumperanim_ringAnimOffset : 0.0f);
   return S_OK;
}

STDMETHODIMP Bumper::get_Orientation(float *pVal)
{
   *pVal = m_d.m_orientation;
   return S_OK;
}

STDMETHODIMP Bumper::put_Orientation(float newVal)
{
   m_d.m_orientation = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_Threshold(float *pVal)
{
   *pVal = m_d.m_threshold;
   return S_OK;
}

STDMETHODIMP Bumper::put_Threshold(float newVal)
{
   m_d.m_threshold = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_CapMaterial(BSTR *pVal)
{
   *pVal = MakeWideBSTR(m_d.m_szCapMaterial);
   return S_OK;
}

STDMETHODIMP Bumper::put_CapMaterial(BSTR newVal)
{
   m_d.m_szCapMaterial = MakeString(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_RingMaterial(BSTR *pVal)
{
   *pVal = MakeWideBSTR(m_d.m_szRingMaterial);
   return S_OK;
}

STDMETHODIMP Bumper::put_RingMaterial(BSTR newVal)
{
   m_d.m_szRingMaterial = MakeString(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_BaseMaterial(BSTR *pVal)
{
   *pVal = MakeWideBSTR(m_d.m_szBaseMaterial);
   return S_OK;
}

STDMETHODIMP Bumper::put_BaseMaterial(BSTR newVal)
{
   m_d.m_szBaseMaterial = MakeString(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_SkirtMaterial(BSTR *pVal)
{
   *pVal = MakeWideBSTR(m_d.m_szSkirtMaterial);
   return S_OK;
}

STDMETHODIMP Bumper::put_SkirtMaterial(BSTR newVal)
{
   m_d.m_szSkirtMaterial = MakeString(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_X(float *pVal)
{
   *pVal = m_d.m_vCenter.x;
   return S_OK;
}

STDMETHODIMP Bumper::put_X(float newVal)
{
   m_d.m_vCenter.x = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_Y(float *pVal)
{
   *pVal = m_d.m_vCenter.y;
   return S_OK;
}

STDMETHODIMP Bumper::put_Y(float newVal)
{
   m_d.m_vCenter.y = newVal;
   return S_OK;
}

STDMETHODIMP Bumper::get_Surface(BSTR *pVal)
{
   *pVal = MakeWideBSTR(m_d.m_szSurface);
   return S_OK;
}

STDMETHODIMP Bumper::put_Surface(BSTR newVal)
{
   m_d.m_szSurface = MakeString(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_HasHitEvent(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_hitEvent);
   return S_OK;
}

STDMETHODIMP Bumper::put_HasHitEvent(VARIANT_BOOL newVal)
{
   m_d.m_hitEvent = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_Collidable(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_collidable);
   return S_OK;
}

STDMETHODIMP Bumper::put_Collidable(VARIANT_BOOL newVal)
{
   m_d.m_collidable = VBTOb(newVal);
   if (m_pbumperhitcircle)
      m_pbumperhitcircle->m_enabled = m_d.m_collidable;
   if (m_partHost != nullptr)
   {
      // the physical bumper is not there at all: no contact, no switch, no coil, no events, the parts back at rest
      m_partHost->m_enabled = m_d.m_collidable;
      m_bumperModel->SetCollidable(m_d.m_collidable);
   }

   return S_OK;
}

STDMETHODIMP Bumper::get_CapVisible(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_capVisible);
   return S_OK;
}

STDMETHODIMP Bumper::put_CapVisible(VARIANT_BOOL newVal)
{
   m_d.m_capVisible = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_BaseVisible(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_baseVisible);
   return S_OK;
}

STDMETHODIMP Bumper::put_BaseVisible(VARIANT_BOOL newVal)
{
   m_d.m_baseVisible = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_RingVisible(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_ringVisible);
   return S_OK;
}

STDMETHODIMP Bumper::put_RingVisible(VARIANT_BOOL newVal)
{
   m_d.m_ringVisible = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_SkirtVisible(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_skirtVisible);
   return S_OK;
}

STDMETHODIMP Bumper::put_SkirtVisible(VARIANT_BOOL newVal)
{
   m_d.m_skirtVisible = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_ReflectionEnabled(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_d.m_reflectionEnabled);
   return S_OK;
}

STDMETHODIMP Bumper::put_ReflectionEnabled(VARIANT_BOOL newVal)
{
   m_d.m_reflectionEnabled = VBTOb(newVal);
   return S_OK;
}

STDMETHODIMP Bumper::get_EnableSkirtAnimation(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_enableSkirtAnimation);
   return S_OK;
}

STDMETHODIMP Bumper::put_EnableSkirtAnimation(VARIANT_BOOL newVal)
{
   const bool val = VBTOb(newVal);
   if(m_enableSkirtAnimation != val)
   {
      if (!val)
         m_updateSkirt = true;
      m_enableSkirtAnimation = val;
   }

   return S_OK;
}

STDMETHODIMP Bumper::PlayHit()
{
   if (m_partHost != nullptr)
      return S_OK;   // the physical bumper's ring and skirt move by themselves
   if ( m_pbumperhitcircle )
      m_pbumperhitcircle->m_bumperanim_hitEvent = true;

   return S_OK;
}

STDMETHODIMP Bumper::get_SkirtZ(float *pVal)
{
   *pVal = m_physSkirtZ;
   return S_OK;
}

STDMETHODIMP Bumper::get_SpoonZ(float *pVal)
{
   *pVal = m_physSpoon;
   return S_OK;
}

STDMETHODIMP Bumper::get_SwitchClosed(VARIANT_BOOL *pVal)
{
   *pVal = FTOVB(m_physSwitch);
   return S_OK;
}

STDMETHODIMP Bumper::get_CoilCurrent(float *pVal)
{
   *pVal = m_physCoil;
   return S_OK;
}

// an optional numeric script argument (a missing one arrives as an error or empty variant)
static bool OptionalNumber(const VARIANT &v, double &out)
{
   const VARIANT *p = &v;
   if (V_VT(p) == (VT_VARIANT | VT_BYREF))
      p = V_VARIANTREF(p);
   const VARTYPE t = V_VT(p) & ~VT_BYREF;
   const bool byref = (V_VT(p) & VT_BYREF) != 0;
   switch (t)
   {
   case VT_R4: out = byref ? *V_R4REF(p) : V_R4(p); return true;
   case VT_R8: out = byref ? *V_R8REF(p) : V_R8(p); return true;
   case VT_I2: out = byref ? *V_I2REF(p) : V_I2(p); return true;
   case VT_I4: out = byref ? *V_I4REF(p) : V_I4(p); return true;
   default: return false;
   }
}

STDMETHODIMP Bumper::Solenoid(VARIANT_BOOL enabled, VARIANT volts, VARIANT duty)
{
   if (m_partHost == nullptr || m_bumperModel == nullptr)
      return S_OK;   // the stock bumper has no coil to drive
   double v = -1.0, d = 1.0;
   OptionalNumber(volts, v);
   if (OptionalNumber(duty, d))
      d = std::min(1.0, std::max(0.0, d));
   JetBumper::EnginePart &model = *m_bumperModel;
   if (!model.Solenoid(VBTOb(enabled), v, d) && model.collidable)
   {
      static bool warned = false;   // held drive: the call is ignored, once per run
      if (!warned)
      {
         warned = true;
         const std::string msg = "Bumper " + GetName() + ": Solenoid is ignored with coil_drive = held";
         PLOGW << msg;
         if (g_pplayer != nullptr && g_pplayer->m_liveUI != nullptr)
            g_pplayer->m_liveUI->PushNotification(msg, 8000);
      }
   }
   return S_OK;
}

STDMETHODIMP Bumper::get_RotX(float *pVal)
{
   *pVal = m_partHost != nullptr ? m_physRotX : m_rotx;
   return S_OK;
}

STDMETHODIMP Bumper::get_RotY(float *pVal)
{
   *pVal = m_partHost != nullptr ? m_physRotY : m_roty;
   return S_OK;
}

// license:GPLv3+

#pragma once

#include "core/resourceid.h"
#include "math/matrix.h"
#include "parts/Collection.h"
#include "parts/pintable.h"
#include "physics/hitable.h"
#include "renderer/Renderable.h"
#include "renderer/Texture.h"
#include "utils/eventproxy.h"

class BumperHitCircle;
class MeshBuffer;
class ContactPartHost;
namespace JetBumper { class EnginePart; }

class BumperData final : public BaseProperty
{
public:
   Vertex2D m_vCenter;
   float m_radius;
   float m_force; // force the bumper kicks back with
   float m_heightScale;
   float m_orientation;
   float m_ringSpeed;
   float m_ringDropOffset;
   string m_szCapMaterial;
   string m_szBaseMaterial;
   string m_szSkirtMaterial;
   string m_szRingMaterial;
   string m_szSurface;
   bool m_capVisible;
   bool m_baseVisible;
   bool m_ringVisible;
   bool m_skirtVisible;
};

class Bumper :
   //public CComObjectRootEx<CComSingleThreadModel>,
   public IDispatchImpl<IBumper, &IID_IBumper, &LIBID_VPinballLib>,
   //public ISupportErrorInfo,
   public CComObjectRoot,
   public CComCoClass<Bumper, &CLSID_Bumper>,
   public EventProxy<Bumper, &DIID_IBumperEvents>,
   public IConnectionPointContainerImpl<Bumper>,
   public IProvideClassInfo2Impl<&CLSID_Bumper, &DIID_IBumperEvents, &LIBID_VPinballLib>,
   public IEditable,
   public IHitable,
   public IRenderable,
   public IScriptable,
   public IFireEvents,
   public IPerPropertyBrowsing // Ability to fill in dropdown in property browser
{
public:
#ifdef VPX_MANUAL_SCRIPT_DISPATCH
   STDMETHOD(GetIDsOfNames)(REFIID /*riid*/, LPOLESTR* rgszNames, UINT cNames, LCID lcid,DISPID* rgDispId);
   STDMETHOD(Invoke)(DISPID dispIdMember, REFIID /*riid*/, LCID lcid, WORD wFlags, DISPPARAMS* pDispParams, VARIANT* pVarResult, EXCEPINFO* pExcepInfo, UINT* puArgErr);
   STDMETHOD(GetDocumentation)(MEMBERID index, BSTR *pBstrName, BSTR *pBstrDocString, DWORD *pdwHelpContext, BSTR *pBstrHelpFile);
   HRESULT FireDispID(const DISPID dispid, DISPPARAMS * const pdispparams) final;
#endif
   Bumper() { m_d.m_ringDropOffset = 0.0f; }
   virtual ~Bumper();

   BEGIN_COM_MAP(Bumper)
      COM_INTERFACE_ENTRY(IDispatch)
      COM_INTERFACE_ENTRY(IBumper)
      //COM_INTERFACE_ENTRY(ISupportErrorInfo)
      COM_INTERFACE_ENTRY_IMPL(IConnectionPointContainer)
      COM_INTERFACE_ENTRY(IPerPropertyBrowsing)
      COM_INTERFACE_ENTRY(IProvideClassInfo)
      COM_INTERFACE_ENTRY(IProvideClassInfo2)
   END_COM_MAP()
   //DECLARE_NOT_AGGREGATABLE(Bumper)
   // Remove the comment from the line above if you don't want your object to
   // support aggregation.

   STANDARD_EDITABLE_DECLARES(Bumper, eItemBumper, BUMPER)

   BEGIN_CONNECTION_POINT_MAP(Bumper)
      CONNECTION_POINT_ENTRY(DIID_IBumperEvents)
   END_CONNECTION_POINT_MAP()

   DECLARE_REGISTRY_RESOURCEID(IDR_BUMPER)

   // ISupportsErrorInfo
   STDMETHOD(InterfaceSupportsErrorInfo)(REFIID riid);

   void Translate(const Vertex2D &offset) final;
   Vertex2D GetCenter() const final;
   void SetDefaultPhysics(const bool fromMouseClick) final;
   void ExportMesh(ObjLoader &loader) final;

   // IEditable implementation
   void WriteRegDefaults() final;

   // IBumper
   STDMETHOD(get_BaseMaterial)(/*[out, retval]*/ BSTR *pVal);
   STDMETHOD(put_BaseMaterial)(/*[in]*/ BSTR newVal);
   STDMETHOD(get_SkirtMaterial)(/*[out, retval]*/ BSTR *pVal);
   STDMETHOD(put_SkirtMaterial)(/*[in]*/ BSTR newVal);
   STDMETHOD(get_Surface)(/*[out, retval]*/ BSTR *pVal);
   STDMETHOD(put_Surface)(/*[in]*/ BSTR newVal);
   STDMETHOD(get_Y)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Y)(/*[in]*/ float newVal);
   STDMETHOD(get_X)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_X)(/*[in]*/ float newVal);
   STDMETHOD(get_CapMaterial)(/*[out, retval]*/ BSTR *pVal);
   STDMETHOD(put_CapMaterial)(/*[in]*/ BSTR newVal);
   STDMETHOD(get_RingMaterial)(/*[out, retval]*/ BSTR *pVal);
   STDMETHOD(put_RingMaterial)(/*[in]*/ BSTR newVal);
   STDMETHOD(get_Threshold)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Threshold)(/*[in]*/ float newVal);
   STDMETHOD(get_Force)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Force)(/*[in]*/ float newVal);
   STDMETHOD(get_HeightScale)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_HeightScale)(/*[in]*/ float newVal);
   STDMETHOD(get_RingSpeed)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_RingSpeed)(/*[in]*/ float newVal);
   STDMETHOD(get_Orientation)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Orientation)(/*[in]*/ float newVal);
   STDMETHOD(get_RingDropOffset)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_RingDropOffset)(/*[in]*/ float newVal);
   STDMETHOD(get_CurrentRingOffset)(/*[out, retval]*/ float *pVal);
   STDMETHOD(get_Radius)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Radius)(/*[in]*/ float newVal);
   STDMETHOD(get_HasHitEvent)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_HasHitEvent)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_Collidable)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_Collidable)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_CapVisible)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_CapVisible)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_BaseVisible)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_BaseVisible)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_RingVisible)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_RingVisible)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_SkirtVisible)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_SkirtVisible)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_ReflectionEnabled)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_ReflectionEnabled)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_Scatter)(/*[out, retval]*/ float *pVal);
   STDMETHOD(put_Scatter)(/*[in]*/ float newVal);
   STDMETHOD(get_EnableSkirtAnimation)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(put_EnableSkirtAnimation)(/*[in]*/ VARIANT_BOOL newVal);
   STDMETHOD(get_RotX)(/*[out, retval]*/ float *pVal);
   STDMETHOD(get_RotY)(/*[out, retval]*/ float *pVal);
   STDMETHOD(PlayHit)();
   // physical bumper (unified engine, docs/unified-physics/JetBumperDesign.txt)
   STDMETHOD(get_SkirtZ)(/*[out, retval]*/ float *pVal);
   STDMETHOD(get_SpoonZ)(/*[out, retval]*/ float *pVal);
   STDMETHOD(get_SwitchClosed)(/*[out, retval]*/ VARIANT_BOOL *pVal);
   STDMETHOD(get_CoilCurrent)(/*[out, retval]*/ float *pVal);
   STDMETHOD(Solenoid)(/*[in]*/ VARIANT_BOOL enabled, /*[in, optional]*/ VARIANT volts, /*[in, optional]*/ VARIANT duty);
   // the pose of the physical model, written by the host every physics cycle (degrees, VPX units)
   void SetPhysicalPose(float rotX, float rotY, float ringOffsetU, float skirtDropU, float skirtZU, float spoonDropU, bool switchClosed, float coilA);

   BumperData m_d;

private:
   void UpdateSkirt(const bool doCalculation);
   void GenerateBaseMesh(Vertex3D_NoTex2 *buf) const;
   void GenerateSocketMesh(Vertex3D_NoTex2 *buf) const;
   void GenerateRingMesh(Vertex3D_NoTex2 *buf) const;
   void GenerateCapMesh(Vertex3D_NoTex2 *buf) const;
   // the drawing's frame, the one copy (RenderSetup and the static hosts of the base and cap, surface bundle D): the orientation's turn, the base height (the surface's height at the
   // centre) and, for skirtOdMm > 0 (the physical bumper), the physical render radius 0.5 skirt_od / 1.2445 and height twice it
   void SetDrawFrame(double skirtOdMm);

   Renderer *m_renderer = nullptr;
   std::shared_ptr<MeshBuffer> m_baseMeshBuffer;
   std::shared_ptr<MeshBuffer> m_socketMeshBuffer;
   std::shared_ptr<MeshBuffer> m_ringMeshBuffer;
   std::shared_ptr<MeshBuffer> m_capMeshBuffer;
   std::shared_ptr<MeshBuffer> m_baseEdgeBuffer; // Editor wireframes, built on demand
   std::shared_ptr<MeshBuffer> m_socketEdgeBuffer;
   std::shared_ptr<MeshBuffer> m_ringEdgeBuffer;
   std::shared_ptr<MeshBuffer> m_capEdgeBuffer;

   Matrix3D m_fullMatrix;
   Vertex3D_NoTex2 *m_ringVertices = nullptr;
   std::unique_ptr<Texture> m_ringTexture;
   std::unique_ptr<Texture> m_skirtTexture;
   std::unique_ptr<Texture> m_baseTexture;
   std::unique_ptr<Texture> m_capTexture;

   float   m_baseHeight;
   float   m_skirtCounter = 0.0f;
   bool    m_updateSkirt = false;
   bool    m_doSkirtAnimation = false;
   bool    m_enableSkirtAnimation = true;
   bool    m_ringDown = false;
   bool    m_ringAnimate = false;

   BumperHitCircle *m_pbumperhitcircle = nullptr;

   // physical model (null host = the stock bumper)
   ContactPartHost *m_partHost = nullptr;
   std::shared_ptr<JetBumper::EnginePart> m_bumperModel;
   float m_physRotX = 0.0f, m_physRotY = 0.0f, m_physRing = 0.0f, m_physSkirtDrop = 0.0f, m_physSkirtZ = 0.0f, m_physSpoon = 0.0f, m_physCoil = 0.0f;
   bool m_physSwitch = false;
   float m_drawRotX = 1e9f, m_drawRotY = 1e9f, m_drawRing = 1e9f, m_drawSkirtDrop = 1e9f;   // the pose the meshes were last built for
   bool m_physRender = false;                  // the meshes are drawn at the physical size and animated from the model
   float m_renderRadius = 0.0f, m_renderHeight = 0.0f, m_skirtRestU = 5.0f, m_skirtKzU = 0.0f, m_ringMidU = 0.0f, m_ringKzU = 0.0f;
   void BuildSkirt(float rotX, float rotY, float dzU);
   float RingOffsetNow() const;
   float RenderRadius() const { return m_physRender ? m_renderRadius : m_d.m_radius; }
   float RenderHeight() const { return m_physRender ? m_renderHeight : m_d.m_heightScale; }
   void UpdateAnimationPhysical();
   void UpdateSkirtPhysical();

   float   m_rotx = 0.0f; // only for reading through script
   float   m_roty = 0.0f;
};

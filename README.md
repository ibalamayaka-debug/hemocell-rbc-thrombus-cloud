# HemoCell 3D Capillary RBC & Thrombosis Microscale Cloud Workbench

Interactive cloud-native 3D **cellular blood flow, red blood cell deformation, platelet margination & mural thrombosis** microscale simulation platform powered by genuine **[HemoCell 2.6](https://github.com/UvaCsl/HemoCell)** + **Palabos D3Q19 Lattice Boltzmann Method (LBM)** + **Immersed Boundary Method (IBM)** on **Modal** serverless 12-core compute, edge-cached on **Cloudflare Workers + KV**, and rendered in real-time 3D WebGL via **React + VTK.js**.

- **Live Web App:** https://hemocell-rbc-thrombus-cloud.ibalamayaka.workers.dev
- **Cloud Compute Endpoint:** `https://ibalamayaka-debug--hemocell-rbc-thrombus-3d-fastapi-app.us-east.modal.run`

## Microscale Physics & Constitutive Models

1. **Palabos 3D D3Q19 Lattice Boltzmann Plasma Flow**
   - `GuoExternalForceBGKdynamics` with periodic axial pressure-gradient driving and exact voxelized `BounceBack` microvessel + asymmetric mural thrombus lumen walls.
2. **Zavodszky et al. (2017) Deformable Red Blood Cell Mechanics (`RbcHighOrderModel`)**
   - 3D triangulated biconcave discocyte membranes with link, bending, local area, and volume conservation forces coupled two-way to blood plasma via IBM.
   - Modulated directly by `rbc_stiffness_scale` (`0.5×` soft healthy → `6.0×` stiffened sickle/malaria RBCs).
3. **Oblate Ellipsoidal Platelets (`PltSimpleModel`) & Thrombosis Shear Risk**
   - Captures RBC axial migration, **Cell-Free Layer (CFL)** formation, **Platelet Margination** to the vessel wall, and pathological high-shear vWF unfolding zones ($\dot{\gamma} > 3{,}000\text{ s}^{-1}$) over a stenotic mural thrombus crest.
4. **8 Clinical Microcirculation Presets (Fine Mesh: `0.50 µm` LBM + `1,280-tri` Official Zavodszky RBCs)**
   - `stent_strut_thrombus` — **Dual 3D Annular Micro-Stent Struts & In-Stent Thrombosis Wake** (`88×50×50 = 220,000` cells)
   - `concentric_venturi_hemolysis` — **360° Symmetric Concentric Venturi Stenosis & RBC Hemolysis Shear Jet** (`88×50×50 = 220,000` cells)
   - `malaria_microembolism` — **Malaria-Parasitized Stiffened RBC (`4.8×`) High-Hct Microvascular Occlusion** (`88×38×38 = 127,072` cells)
   - `micro_aneurysm_stasis` — **3D Saccular Micro-Aneurysm Vortex & Dome Fundus Stasis Clot** (`88×63×42 = 232,848` cells, smooth-filleted berry aneurysm dome + intra-aneurysmal swirling recirculation + trapped platelets & RBCs)
   - `stenosis_thrombus` — Stenotic mural thrombus & vWF high-shear platelet activation (`88×50×50 = 220,000` cells)
   - `arteriole_margination` — Fahraeus-Lindqvist Cell-Free Layer & platelet wall margination (`88×50×50 = 220,000` cells)
   - `capillary_parachute` — Single-file capillary RBC parachute/bullet folding (`80×30×30 = 72,000` cells)
   - `sickle_stiff_rbc` — Pathologically stiffened RBC microvascular resistance & high tension (`88×42×42 = 155,232` cells)

## Mesh Refinement Study (Coarse `0.65 µm / 320-tri` vs Fine `0.50 µm / 1,280-tri`)

| Case | Coarse Grid / RBC Mesh | Fine Grid / RBC Mesh | Key Physical & Numerical Improvements |
|------|------------------------|----------------------|---------------------------------------|
| `stenosis_thrombus` | `68×40×40` (108.8k) · 320-tri | `88×50×50` (220k) · 1,280-tri | Eliminated coarse-triangle force spike (`7,003 → 276.8 pN`), preserved `20` RBCs (vs `16`), sharper peak shear (`13,881 → 14,248 s⁻¹`) |
| `arteriole_margination` | `68×40×40` (108.8k) · 320-tri | `88×50×50` (220k) · 1,280-tri | Poiseuille $U_{\max}/U_{\text{mean}}$ improved from `2.27` (13.5% error) to **`2.023` (1.1% from exact 2.00)**; eliminated `24,162 pN` force spike → `3.0 pN` |
| `capillary_parachute` | `62×24×24` (35.7k) · 320-tri | `80×30×30` (72k) · 1,280-tri | Smooth non-zero membrane tension (`0.0 → 1.2 pN`), realistic Fahraeus-Lindqvist $\eta_{\text{rel}} = 1.04\times$, sharper 1.74 µm CFL |
| `sickle_stiff_rbc` | `68×34×34` (78.6k) · 320-tri | `88×42×42` (155.2k) · 1,280-tri | Sharper stenotic shear (`9,656 → 9,930 s⁻¹`), clean `5×` stiffened force separation (`1.65 pN` mean vs `0.42 pN` healthy) without `1,410 pN` spike |

All 16-frame 3D VTP meshes are serialized using **binary + ZLib compression** (`format="binary"`, `vtkZLibDataCompressor`), keeping each 4-frame bundle at ~4.4 MB even with 4× finer `1,280`-triangle RBC membranes.

## Development & Deployment

```bash
# 1. Deploy Modal 12-core HemoCell + Palabos backend
modal deploy compute/modal_app.py

# 2. Build & deploy Cloudflare Worker + SPA
npm install
npm run build
npm run deploy
```

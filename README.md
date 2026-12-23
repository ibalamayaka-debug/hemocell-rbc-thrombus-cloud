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
4. **4 Clinical Microcirculation Presets**
   - `stenosis_thrombus` — Stenotic mural thrombus & vWF high-shear platelet activation
   - `arteriole_margination` — Fahraeus-Lindqvist Cell-Free Layer & platelet wall margination
   - `capillary_parachute` — Single-file capillary RBC parachute/bullet folding
   - `sickle_stiff_rbc` — Pathologically stiffened RBC microvascular resistance & high tension

## Development & Deployment

```bash
# 1. Deploy Modal 12-core HemoCell + Palabos backend
modal deploy compute/modal_app.py

# 2. Build & deploy Cloudflare Worker + SPA
npm install
npm run build
npm run deploy
```

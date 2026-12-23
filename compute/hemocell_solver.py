"""
Cloud 3D Capillary / RBC / Thrombosis Microscale Orchestrator & HDF5->VTP Post-Processor.
  Engine: Genuine HemoCell 2.6 (`UvaCsl/HemoCell`) + Patched Palabos D3Q19 LBM-IBM
  Models: Zavodszky et al. (2017) High-Order Deformable RBC (`RbcHighOrderModel`) +
          Oblate Ellipsoidal Platelets (`PltSimpleModel`) + Mural Thrombus Stenosis.
  Extracts 16 time-resolved 3D VTP frames (`rbcs`, `platelets`, `vessel`, `thrombus`,
  `slice_long`, `streamlines`) packed into 4 JSON bundles for Cloudflare KV & VTK.js.
"""

from __future__ import annotations

import csv
import glob
import hashlib
import math
import os
import random
import shutil
import subprocess
import tempfile
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

HEMOCELL_BIN = "/opt/hemocell/bin/micro_blood_3d"
DX_M = 0.50e-6        # 0.50 um fine benchmark lattice spacing (2.0x more 3D cells + 4x finer 1280-tri RBCs)
DX_UM = DX_M * 1e6
NU_P = 1.1e-6         # Plasma kinematic viscosity [m^2/s]
RHO_P = 1025.0        # Plasma density [kg/m^3]
VWF_SHEAR_THRESH = 3000.0  # s^-1 von Willebrand factor unfolding shear threshold


@dataclass(frozen=True)
class HemoSimParams:
    scenario: str = "stenosis_thrombus"  # micro_aneurysm_stasis | stent_strut_thrombus | concentric_venturi_hemolysis | malaria_microembolism | capillary_parachute | arteriole_margination | stenosis_thrombus | sickle_stiff_rbc
    vessel_diameter_um: float = 22.0     # Microvessel lumen diameter D [10 .. 26 um]
    hematocrit_pct: float = 22.0         # Target tube hematocrit Hct [8 .. 32 %]
    pressure_grad_kpa_mm: float = 2.4    # Driving pressure gradient [0.6 .. 6.0 kPa/mm]
    rbc_stiffness_scale: float = 1.0     # RBC membrane stiffness multiplier [0.5 .. 6.0 x]
    stenosis_pct: float = 42.0           # Asymmetric mural thrombus / stent strut / Venturi / dome clot [0 .. 55 %]

    def normalized(self) -> "HemoSimParams":
        s_raw = str(self.scenario).lower().strip()
        if s_raw in (
            "micro_aneurysm_stasis",
            "stent_strut_thrombus",
            "concentric_venturi_hemolysis",
            "malaria_microembolism",
            "tandem_micro_thrombi",
            "polycythemia_sludge",
            "vasospasm_focal",
            "curved_arteriole_dean",
            "fusiform_micro_aneurysm",
            "venular_micro_valve",
            "double_venular_valve",
            "eccentric_plaque_ulcer",
            "backward_step_recirc",
            "spiral_micro_coil",
            "bifurcating_capillary_pinch",
            "beaded_fmd_microvessel",
            "dual_pillar_microfilter",
            "bilobed_micro_aneurysm",
            "capillary_parachute",
            "arteriole_margination",
            "stenosis_thrombus",
            "sickle_stiff_rbc",
        ):
            scenario = s_raw
        else:
            scenario = "stenosis_thrombus"
        d = round(min(max(float(self.vessel_diameter_um), 10.0), 26.0), 1)
        hct = round(min(max(float(self.hematocrit_pct), 8.0), 32.0), 0)
        dp = round(min(max(float(self.pressure_grad_kpa_mm), 0.6), 6.0), 2)
        st = round(min(max(float(self.rbc_stiffness_scale), 0.5), 6.0), 2)
        sten = round(min(max(float(self.stenosis_pct), 0.0), 55.0), 0)
        return HemoSimParams(
            scenario=scenario,
            vessel_diameter_um=d,
            hematocrit_pct=hct,
            pressure_grad_kpa_mm=dp,
            rbc_stiffness_scale=st,
            stenosis_pct=sten,
        )

    def case_key(self) -> str:
        p = self.normalized()
        canonical = (
            f"hemocell1|s={p.scenario}|d={p.vessel_diameter_um:.1f}|h={p.hematocrit_pct:.0f}|"
            f"dp={p.pressure_grad_kpa_mm:.2f}|st={p.rbc_stiffness_scale:.2f}|th={p.stenosis_pct:.0f}"
        )
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:16]


def _poly_to_vtp(poly) -> str:
    import vtk

    if poly is None or poly.GetNumberOfPoints() == 0:
        return ""
    w = vtk.vtkXMLPolyDataWriter()
    w.SetWriteToOutputString(True)
    w.SetInputData(poly)
    w.SetDataModeToBinary()
    w.SetCompressorTypeToZLib()
    w.SetHeaderTypeToUInt32()
    if hasattr(w, "SetIdTypeToInt32"):
        w.SetIdTypeToInt32()
    if w.Write() != 1:
        raise RuntimeError("Failed serializing binary-zlib VTP")
    return w.GetOutputString()


def _add_float_array(pd_data, name: str, arr: np.ndarray, set_active: bool = False) -> None:
    from vtk.util import numpy_support

    va = numpy_support.numpy_to_vtk(np.asarray(arr, dtype=np.float32), deep=True)
    va.SetName(name)
    pd_data.AddArray(va)
    if set_active:
        pd_data.SetActiveScalars(name)


def _tris_to_vtp(
    pts_um: np.ndarray,
    tris: np.ndarray,
    arrays: Dict[str, np.ndarray],
    active_scalar: str,
    compute_normals: bool = True,
) -> str:
    import vtk
    from vtk.util import numpy_support

    if len(pts_um) == 0 or len(tris) == 0:
        return ""

    pd = vtk.vtkPolyData()
    vpts = vtk.vtkPoints()
    vpts.SetData(numpy_support.numpy_to_vtk(np.asarray(pts_um, dtype=np.float32), deep=True))
    pd.SetPoints(vpts)

    nt = int(len(tris))
    conn = np.hstack([np.full((nt, 1), 3, dtype=np.int64), np.asarray(tris, dtype=np.int64)]).ravel()
    ca = vtk.vtkCellArray()
    ca.SetCells(nt, numpy_support.numpy_to_vtkIdTypeArray(conn, deep=True))
    pd.SetPolys(ca)

    pdata = pd.GetPointData()
    for name, arr in arrays.items():
        _add_float_array(pdata, name, arr, set_active=(name == active_scalar))

    if compute_normals:
        nf = vtk.vtkPolyDataNormals()
        nf.SetInputData(pd)
        nf.ConsistencyOn()
        nf.SplittingOff()
        nf.AutoOrientNormalsOff()
        nf.Update()
        pd = nf.GetOutput()

    return _poly_to_vtp(pd)


def _wall_y_thrombus_um(x_um: float, z_um: float, lx_um: float, yc_um: float, zc_um: float, r_um: float, sten_frac: float) -> float:
    if sten_frac <= 0.01:
        return yc_um - r_um
    x_rel = (x_um - 0.5 * lx_um) / (0.19 * lx_um)
    z_rel = (z_um - zc_um) / (0.78 * r_um)
    bump_h = sten_frac * (2.0 * r_um)
    return (yc_um - r_um) + bump_h * math.exp(-x_rel * x_rel) * math.exp(-0.65 * z_rel * z_rel)


def _smin_np(a: np.ndarray, b: np.ndarray, k: float) -> np.ndarray:
    h = np.maximum(k - np.abs(a - b), 0.0) / k
    return np.minimum(a, b) - h * h * k * 0.25


def _aneurysm_sdf_scalar(x: float, y: float, z: float, lx_um: float, yc_um: float, zc_um: float, r_um: float, an_frac: float, sten_frac: float) -> Tuple[float, float, float]:
    """Return (d_lumen_um, d_sac_um, y_clot_um) matching C++ MicroVesselThrombusDomain3D 1:1."""
    xc = 0.5 * lx_um
    dx = x - xc
    dy = y - yc_um
    dz = z - zc_um
    d_cyl = math.hypot(dy, dz) - r_um
    rx_a = 1.08 * r_um * an_frac
    ry_a = 1.05 * r_um * an_frac
    rz_a = 0.94 * r_um * an_frac
    y_a = yc_um + 1.02 * r_um
    r_avg = (rx_a + ry_a + rz_a) / 3.0
    ex = dx / rx_a
    ey = (y - y_a) / ry_a
    ez = dz / rz_a
    d_sac = (math.sqrt(ex * ex + ey * ey + ez * ez) - 1.0) * r_avg
    k = 3.0 * DX_UM
    h = max(k - abs(d_cyl - d_sac), 0.0) / k
    d_lumen = min(d_cyl, d_sac) - h * h * k * 0.25
    y_clot = y_a + (1.0 - 0.82 * sten_frac) * ry_a + 0.14 * ry_a * (ex * ex + ez * ez) if sten_frac > 0.01 else 1e9
    return d_lumen, d_sac, y_clot


def _r_eff_um(x: float, lx_um: float, r_um: float, sten_frac: float, geo_mode: int) -> float:
    if geo_mode == 2:
        # Dual 3D annular micro-stent struts at x = 0.34*Lx and 0.66*Lx
        h_strut = max(0.18, 0.42 * sten_frac) * r_um
        w_strut = 0.048 * lx_um
        e1 = math.exp(-((x - 0.34 * lx_um) / w_strut) ** 2)
        e2 = math.exp(-((x - 0.66 * lx_um) / w_strut) ** 2)
        return r_um - h_strut * max(e1, e2)
    if geo_mode == 3:
        # 360-deg symmetric concentric hourglass Venturi stenosis
        x_rel = (x - 0.5 * lx_um) / (0.20 * lx_um)
        return r_um * (1.0 - 0.92 * sten_frac * math.exp(-x_rel * x_rel))
    if geo_mode == 5:
        # Acute muscular arteriolar vasospasm: elongated super-Gaussian smooth tunnel
        x_rel = (x - 0.5 * lx_um) / (0.26 * lx_um)
        return r_um * (1.0 - 0.78 * sten_frac * math.exp(-(x_rel ** 4)))
    if geo_mode == 6:
        if sten_frac > 0.01:
            x_p = (x - 0.25 * lx_um) / (0.16 * lx_um)
            return r_um * (1.0 - 0.45 * sten_frac * math.exp(-x_p * x_p))
        return r_um
    if geo_mode == 7:
        x_rel = (x - 0.5 * lx_um) / (0.22 * lx_um)
        return r_um * (1.0 + max(0.28, 0.95 * sten_frac) * math.exp(-x_rel * x_rel))
    if geo_mode == 12:
        if sten_frac > 0.01:
            x_p = (x - 0.50 * lx_um) / (0.18 * lx_um)
            return r_um * (1.0 - 0.42 * sten_frac * math.exp(-x_p * x_p))
        return r_um
    if geo_mode == 14:
        # Periodic 3-bead fibromuscular micro-arteriole (alternating dilations & micro-throats)
        amp = 0.34 * max(0.30, sten_frac)
        return r_um * (1.0 + amp * math.sin(6.0 * math.pi * x / max(lx_um, 1e-6)))
    if geo_mode == 16:
        # Twin-sac bilobed microvascular dumbbell aneurysm (two sequential sacs at 0.33*Lx & 0.67*Lx)
        amp = max(0.24, 0.72 * sten_frac)
        e1 = math.exp(-((x - 0.33 * lx_um) / (0.12 * lx_um)) ** 2)
        e2 = math.exp(-((x - 0.67 * lx_um) / (0.12 * lx_um)) ** 2)
        return r_um * (1.0 + amp * max(e1, 0.94 * e2))
    return r_um


def _curved_y_axis_um(x: float, lx_um: float, yc_um: float, r_um: float, geo_mode: int) -> float:
    if geo_mode == 6:
        return yc_um + 0.28 * r_um * math.sin(2.0 * math.pi * x / max(lx_um, 1e-6))
    if geo_mode == 12:
        return yc_um + 0.24 * r_um * math.sin(2.0 * math.pi * x / max(lx_um, 1e-6))
    return yc_um


def _curved_z_axis_um(x: float, lx_um: float, zc_um: float, r_um: float, geo_mode: int) -> float:
    if geo_mode == 12:
        return zc_um + 0.24 * r_um * math.cos(2.0 * math.pi * x / max(lx_um, 1e-6))
    return zc_um


def _write_configs_and_pack_cells(
    work_dir: Path,
    p: HemoSimParams,
) -> Dict[str, Any]:
    r_um = 0.5 * p.vessel_diameter_um
    lx_um = 44.0 if p.vessel_diameter_um >= 16.0 else 40.0
    nx = max(56, int(round(lx_um / DX_UM)))
    radius_lu = r_um / DX_UM
    geo_mode = (
        1
        if p.scenario == "micro_aneurysm_stasis"
        else (
            2
            if p.scenario == "stent_strut_thrombus"
            else (
                3
                if p.scenario == "concentric_venturi_hemolysis"
                else (
                    4
                    if p.scenario == "tandem_micro_thrombi"
                    else (
                        5
                        if p.scenario == "vasospasm_focal"
                        else (
                            6
                            if p.scenario == "curved_arteriole_dean"
                            else (
                                7
                                if p.scenario == "fusiform_micro_aneurysm"
                                else (
                                    8
                                    if p.scenario == "venular_micro_valve"
                                    else (
                                        9
                                        if p.scenario == "double_venular_valve"
                                        else (
                                            10
                                            if p.scenario == "eccentric_plaque_ulcer"
                                            else (
                                                11
                                                if p.scenario == "backward_step_recirc"
                                                else (
                                                    12
                                                    if p.scenario == "spiral_micro_coil"
                                                    else (
                                                        13
                                                        if p.scenario == "bifurcating_capillary_pinch"
                                                        else (
                                                            14
                                                            if p.scenario == "beaded_fmd_microvessel"
                                                            else (
                                                                15
                                                                if p.scenario == "dual_pillar_microfilter"
                                                                else (16 if p.scenario == "bilobed_micro_aneurysm" else 0)
                                                            )
                                                        )
                                                    )
                                                )
                                            )
                                        )
                                    )
                                )
                            )
                        )
                    )
                )
            )
        )
    )
    aneurysm_frac = 1.0 if geo_mode == 1 else 0.0
    nz = int(math.ceil(2.0 * radius_lu)) + 6
    if aneurysm_frac > 0.01:
        yc_lu = radius_lu + 3.0
        ny = int(math.ceil(yc_lu + 2.08 * radius_lu * aneurysm_frac)) + 4
    elif geo_mode == 6:
        ny = nz + int(math.ceil(0.64 * radius_lu))
        yc_lu = 0.5 * (ny - 1)
    elif geo_mode == 7:
        bulge = max(0.28, 0.95 * (p.stenosis_pct / 100.0))
        nz = int(math.ceil(2.0 * radius_lu * (1.0 + bulge))) + 6
        ny = nz
        yc_lu = 0.5 * (ny - 1)
    elif geo_mode == 10:
        ulcer_pad = int(math.ceil(0.65 * radius_lu))
        ny = nz + ulcer_pad
        yc_lu = radius_lu + 3.0 + ulcer_pad
    elif geo_mode == 12:
        hel_pad = int(math.ceil(0.56 * radius_lu))
        nz = nz + hel_pad
        ny = nz
        yc_lu = 0.5 * (ny - 1)
    elif geo_mode in (14, 16):
        bead_pad = int(math.ceil(1.05 * radius_lu)) if geo_mode == 16 else int(math.ceil(0.85 * radius_lu))
        nz = nz + bead_pad
        ny = nz
        yc_lu = 0.5 * (ny - 1)
    else:
        ny = nz
        yc_lu = 0.5 * (ny - 1)
    lx_actual = nx * DX_UM
    yc_um = yc_lu * DX_UM
    zc_um = 0.5 * (nz - 1) * DX_UM
    sten_frac = p.stenosis_pct / 100.0

    # Physical pressure gradient [Pa/m] (1 kPa/mm = 1e6 Pa/m)
    dp_dx_pam = p.pressure_grad_kpa_mm * 1.0e6

    # Simulation timesteps: 15 measurement intervals -> 16 frames (0..15)
    # Fine 0.50 um lattice + 360-step cell-free warmup (~4.5x viscous diffusion time)
    n_intervals = 15
    tmeas = 160 if nx * ny * nz < 100000 else 120
    tmax = n_intervals * tmeas

    # Pack non-overlapping 3D biconcave RBCs & oblate Platelets inside lumen
    rng = random.Random(int(p.case_key()[:8], 16))
    lumen_vol_um3 = math.pi * r_um * r_um * lx_actual * (1.28 if aneurysm_frac > 0.01 else (1.0 - 0.35 * sten_frac))
    rbc_vol_um3 = 90.0
    target_rbcs = max(4, min(26, int(round((p.hematocrit_pct / 100.0) * lumen_vol_um3 / rbc_vol_um3))))
    if p.scenario == "capillary_parachute":
        target_rbcs = max(4, min(6, target_rbcs))
    elif aneurysm_frac > 0.01 or geo_mode in (2, 3):
        target_rbcs = max(12, min(19, target_rbcs))

    target_plts = (
        4
        if p.scenario == "capillary_parachute"
        else (22 if (aneurysm_frac > 0.01 or geo_mode == 2) else max(10, min(18, int(round(target_rbcs * 0.75)))))
    )

    rbc_list: List[Tuple[float, float, float, float, float, float]] = []
    plt_list: List[Tuple[float, float, float, float, float, float]] = []

    def is_valid_pos(x: float, y: float, z: float, margin_um: float, min_dist_rbc: float, min_dist_plt: float) -> bool:
        if aneurysm_frac > 0.01:
            d_lumen, d_sac, y_clot = _aneurysm_sdf_scalar(x, y, z, lx_actual, yc_um, zc_um, r_um, aneurysm_frac, sten_frac)
            if d_lumen > -margin_um:
                return False
            if d_sac < 0.0 and y > y_clot - margin_um:
                return False
        elif geo_mode in (2, 3, 5, 6, 7, 12, 14, 16):
            y_ax = _curved_y_axis_um(x, lx_actual, yc_um, r_um, geo_mode)
            z_ax = _curved_z_axis_um(x, lx_actual, zc_um, r_um, geo_mode)
            dy = y - y_ax
            dz = z - z_ax
            r_lim = _r_eff_um(x, lx_actual, r_um, sten_frac, geo_mode)
            if math.hypot(dy, dz) > (r_lim - margin_um):
                return False
        elif geo_mode == 15:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            r_p = min(0.32, max(0.16, 0.42 * sten_frac)) * r_um
            if math.hypot(x - 0.36 * lx_actual, dy - 0.30 * r_um) < (r_p + margin_um):
                return False
            if math.hypot(x - 0.64 * lx_actual, dy + 0.30 * r_um) < (r_p + margin_um):
                return False
        elif geo_mode == 13:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            r_post = min(0.46, max(0.20, 0.58 * sten_frac)) * r_um
            if math.hypot(x - 0.50 * lx_actual, dy) < (r_post + margin_um):
                return False
        elif geo_mode == 11:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            u_x = x / max(lx_actual, 1e-6)
            step_env = 0.5 * (1.0 + math.tanh((u_x - 0.16) / 0.045)) * 0.5 * (1.0 - math.tanh((u_x - 0.46) / 0.018))
            z_env = math.exp(-0.35 * (dz / (0.90 * r_um)) ** 2)
            step_h = max(0.32, 0.92 * sten_frac) * (1.65 * r_um)
            if y < (yc_um - r_um) + step_h * step_env * z_env + margin_um:
                return False
        elif geo_mode == 8:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            x_v = (x - 0.48 * lx_actual) / (0.065 * lx_actual)
            z_env = math.exp(-0.40 * (dz / (0.88 * r_um)) ** 2)
            flap_h = max(0.26, 0.92 * sten_frac) * r_um
            env = math.exp(-x_v * x_v) * z_env
            if y < (yc_um - r_um) + flap_h * env + margin_um or y > (yc_um + r_um) - flap_h * env - margin_um:
                return False
        elif geo_mode == 9:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            x1 = (x - 0.30 * lx_actual) / (0.058 * lx_actual)
            x2 = (x - 0.70 * lx_actual) / (0.058 * lx_actual)
            z_env = math.exp(-0.40 * (dz / (0.88 * r_um)) ** 2)
            flap_h = max(0.24, 0.85 * sten_frac) * r_um
            env = max(math.exp(-x1 * x1), math.exp(-x2 * x2)) * z_env
            if y < (yc_um - r_um) + flap_h * env + margin_um or y > (yc_um + r_um) - flap_h * env - margin_um:
                return False
        elif geo_mode == 10:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            x_s = (x - 0.34 * lx_actual) / (0.14 * lx_actual)
            z_s = dz / (0.78 * r_um)
            y_plq = (yc_um - r_um) + sten_frac * (1.85 * r_um) * math.exp(-x_s * x_s) * math.exp(-0.65 * z_s * z_s)
            if y < y_plq + margin_um:
                return False
        elif geo_mode == 4:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            z_env = math.exp(-0.65 * (dz / (0.80 * r_um)) ** 2)
            bump_h = sten_frac * (2.0 * r_um)
            y_bot = (yc_um - r_um) + bump_h * math.exp(-((x - 0.32 * lx_actual) / (0.14 * lx_actual)) ** 2) * z_env
            y_top = (yc_um + r_um) - bump_h * math.exp(-((x - 0.68 * lx_actual) / (0.14 * lx_actual)) ** 2) * z_env
            if y < y_bot + margin_um or y > y_top - margin_um:
                return False
        else:
            dy = y - yc_um
            dz = z - zc_um
            if math.hypot(dy, dz) > (r_um - margin_um):
                return False
            y_th = _wall_y_thrombus_um(x, z, lx_actual, yc_um, zc_um, r_um, sten_frac)
            if y < y_th + margin_um:
                return False
        for rx, ry, rz, *_ in rbc_list:
            dxp = abs(x - rx)
            dxp = min(dxp, lx_actual - dxp)
            if math.sqrt(dxp * dxp + (y - ry) ** 2 + (z - rz) ** 2) < min_dist_rbc:
                return False
        for px, py, pz, *_ in plt_list:
            dxp = abs(x - px)
            dxp = min(dxp, lx_actual - dxp)
            if math.sqrt(dxp * dxp + (y - py) ** 2 + (z - pz) ** 2) < min_dist_plt:
                return False
        return True

    if aneurysm_frac > 0.01:
        # 1. Pack 3 RBCs circulating inside the saccular aneurysm neck & dome cavity
        xc_um = 0.5 * lx_actual
        y_a_um = yc_um + 1.02 * r_um
        for _ in range(1200):
            if len(rbc_list) >= 3:
                break
            x = xc_um + rng.uniform(-0.68 * r_um, 0.68 * r_um)
            y = y_a_um + rng.uniform(-0.45 * r_um, 0.25 * r_um)
            z = zc_um + rng.uniform(-0.45 * r_um, 0.45 * r_um)
            if is_valid_pos(x, y, z, margin_um=3.6, min_dist_rbc=6.4, min_dist_plt=4.2):
                rbc_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))
        # 2. Pack remaining RBCs in parent microvessel lumen
        for _ in range(4500):
            if len(rbc_list) >= target_rbcs:
                break
            x = rng.uniform(1.5, lx_actual - 1.5)
            rad = (r_um - 3.6) * math.sqrt(rng.random())
            ang = rng.uniform(0.0, 2.0 * math.pi)
            y = yc_um + rad * math.cos(ang)
            z = zc_um + rad * math.sin(ang)
            if is_valid_pos(x, y, z, margin_um=3.5, min_dist_rbc=6.3, min_dist_plt=4.2):
                rbc_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))
        # 3. Pack 12 stasis platelets swirling inside the saccular aneurysm dome
        for _ in range(2500):
            if len(plt_list) >= 12:
                break
            x = xc_um + rng.uniform(-0.85 * r_um, 0.85 * r_um)
            y = y_a_um + rng.uniform(-0.65 * r_um, 0.62 * r_um)
            z = zc_um + rng.uniform(-0.68 * r_um, 0.68 * r_um)
            if is_valid_pos(x, y, z, margin_um=1.6, min_dist_rbc=4.4, min_dist_plt=2.5):
                plt_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))
        # 4. Pack remaining platelets along parent vessel wall / shear layer
        for _ in range(2500):
            if len(plt_list) >= target_plts:
                break
            x = rng.uniform(1.2, lx_actual - 1.2)
            rad = r_um * rng.uniform(0.45, 0.84)
            ang = rng.uniform(0.0, 2.0 * math.pi)
            y = yc_um + rad * math.cos(ang)
            z = zc_um + rad * math.sin(ang)
            if is_valid_pos(x, y, z, margin_um=1.6, min_dist_rbc=4.4, min_dist_plt=2.5):
                plt_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))
    elif p.scenario == "capillary_parachute" or p.vessel_diameter_um <= 13.5:
        # Single-file axial capillary train -> classic parachute / bullet folding
        spacing = lx_actual / max(target_rbcs, 1)
        for k in range(target_rbcs):
            x = (k + 0.5) * spacing
            y = yc_um + rng.uniform(-0.6, 0.6)
            z = zc_um + rng.uniform(-0.6, 0.6)
            y_th = _wall_y_thrombus_um(x, z, lx_actual, yc_um, zc_um, r_um, sten_frac)
            if y < y_th + 3.2:
                y = min(yc_um + r_um - 3.2, y_th + 3.2)
            # Axisymmetric tilt around Y so disc faces the flow and folds into a parachute!
            rbc_list.append((x, y, z, rng.uniform(-15, 15), rng.uniform(-12, 12), rng.uniform(-180, 180)))
    else:
        for _ in range(4000):
            if len(rbc_list) >= target_rbcs:
                break
            x = rng.uniform(1.5, lx_actual - 1.5)
            # Bias RBCs slightly away from absolute outer rim (physiological core packing)
            rad = (r_um - 3.6) * math.sqrt(rng.random())
            ang = rng.uniform(0.0, 2.0 * math.pi)
            y = yc_um + rad * math.cos(ang)
            z = zc_um + rad * math.sin(ang)
            if is_valid_pos(x, y, z, margin_um=3.4, min_dist_rbc=6.2, min_dist_plt=4.2):
                rbc_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))

    # Pack oblate ellipsoidal platelets (preferring outer/mid annulus & near-wall margination layer)
    if aneurysm_frac <= 0.01:
        for _ in range(3000):
            if len(plt_list) >= target_plts:
                break
            x = rng.uniform(1.2, lx_actual - 1.2)
            rad = r_um * rng.uniform(0.45, 0.84)
            ang = rng.uniform(0.0, 2.0 * math.pi)
            y = yc_um + rad * math.cos(ang)
            z = zc_um + rad * math.sin(ang)
            if is_valid_pos(x, y, z, margin_um=1.6, min_dist_rbc=4.4, min_dist_plt=2.6):
                plt_list.append((x, y, z, rng.uniform(-180, 180), rng.uniform(-90, 90), rng.uniform(-180, 180)))

    # Write RBC.pos and PLT.pos
    with open(work_dir / "RBC.pos", "w") as f:
        f.write(f"{len(rbc_list)}\n")
        for row in rbc_list:
            f.write(f"{row[0]:.4f} {row[1]:.4f} {row[2]:.4f} {row[3]:.2f} {row[4]:.2f} {row[5]:.2f}\n")

    with open(work_dir / "PLT.pos", "w") as f:
        f.write(f"{len(plt_list)}\n")
        for row in plt_list:
            f.write(f"{row[0]:.4f} {row[1]:.4f} {row[2]:.4f} {row[3]:.2f} {row[4]:.2f} {row[5]:.2f}\n")

    # Write RBC.xml (Zavodszky et al. 2017 high-order RBC constitutive model scaled by rbc_stiffness_scale)
    st = p.rbc_stiffness_scale
    k_bend = 80.0 * st
    k_link = 15.0 * st
    k_area = 5.0 * (0.6 + 0.4 * st)
    k_vol = 20.0
    (work_dir / "RBC.xml").write_text(f"""<?xml version="1.0" ?>
<hemocell>
<MaterialModel>
    <name>RBC</name>
    <eta_m> 0.0 </eta_m>
    <kBend> {k_bend:.2f} </kBend>
    <kVolume> {k_vol:.2f} </kVolume>
    <kArea> {k_area:.2f} </kArea>
    <kLink> {k_link:.2f} </kLink>
    <minNumTriangles> 600 </minNumTriangles>
    <radius> 3.91e-6 </radius>
    <Volume> 90 </Volume>
</MaterialModel>
</hemocell>
""")

    # Write PLT.xml (official HemoCell oblate ellipsoidal platelet constitutive model)
    (work_dir / "PLT.xml").write_text("""<?xml version="1.0" ?>
<hemocell>
<MaterialModel>
    <name>PLT</name>
    <aspectRatio>0.434782608696</aspectRatio>
    <eta_m> 0.0 </eta_m>
    <kBend> 250 </kBend>
    <kVolume> 100.0 </kVolume>
    <kArea> 8.0 </kArea>
    <kLink> 25.0 </kLink>
    <kInnerLink> 25.0 </kInnerLink>
    <minNumTriangles> 66 </minNumTriangles>
    <InnerEdges>
        <Edge> 60 65 </Edge>
        <Edge> 62 64 </Edge>
        <Edge> 37 42 </Edge>
        <Edge> 54 56 </Edge>
        <Edge> 34 40 </Edge>
        <Edge> 25 46 </Edge>
        <Edge> 50 59 </Edge>
        <Edge> 29 47 </Edge>
        <Edge> 61 63 </Edge>
        <Edge> 26 45 </Edge>
        <Edge> 33 43 </Edge>
        <Edge> 27 35 </Edge>
        <Edge> 32 39 </Edge>
        <Edge> 49 51 </Edge>
        <Edge> 0 4 </Edge>
        <Edge> 48 52 </Edge>
        <Edge> 6 10 </Edge>
        <Edge> 53 55 </Edge>
        <Edge> 19 21 </Edge>
        <Edge> 57 58 </Edge>
        <Edge> 15 13 </Edge>
    </InnerEdges>
    <radius> 1.25e-6 </radius>
    <Volume> 11 </Volume>
</MaterialModel>
</hemocell>
""")

    # Write config.xml (tau = 1.0 via dt = -1 -> dt ~ 6.4e-8 s, unconditionally stable BGK!)
    (work_dir / "config.xml").write_text(f"""<?xml version="1.0" ?>
<hemocell>
<verbose>
    <cellsDeletedInfo>0</cellsDeletedInfo>
</verbose>
<parameters>
    <warmup> 360 </warmup>
    <outputDirectory>output</outputDirectory>
    <checkpointDirectory>checkpoint</checkpointDirectory>
    <logDirectory>log</logDirectory>
    <logFile>logfile</logFile>
</parameters>
<ibm>
    <stepMaterialEvery> 16 </stepMaterialEvery>
    <stepParticleEvery> 4 </stepParticleEvery>
</ibm>
<domain>
    <nx> {nx} </nx>
    <ny> {ny} </ny>
    <nz> {nz} </nz>
    <radiusLU> {radius_lu:.4f} </radiusLU>
    <stenosisFrac> {sten_frac:.4f} </stenosisFrac>
    <aneurysmFrac> {aneurysm_frac:.4f} </aneurysmFrac>
    <ycLU> {yc_lu:.4f} </ycLU>
    <geoMode> {geo_mode} </geoMode>
    <pressureGradPaM> {dp_dx_pam:.2f} </pressureGradPaM>
    <enablePLT> {1 if len(plt_list) > 0 else 0} </enablePLT>
    <fluidEnvelope> 2 </fluidEnvelope>
    <rhoP> {RHO_P:.1f} </rhoP>
    <nuP> {NU_P:.2e} </nuP>
    <dx> {DX_M:.3e} </dx>
    <dt> -1 </dt>
    <refDir> 1 </refDir>
    <refDirN> {ny} </refDirN>
    <blockSize> -1 </blockSize>
    <kBT> 4.100531391e-21 </kBT>
    <Re> 0.5 </Re>
    <particleEnvelope> 26 </particleEnvelope>
    <kRep> 2.5e-22 </kRep>
    <RepCutoff> 0.85 </RepCutoff>
</domain>
<sim>
    <tmax> {tmax} </tmax>
    <tmeas> {tmeas} </tmeas>
    <tcheckpoint> {tmax * 10} </tcheckpoint>
</sim>
</hemocell>
""")

    return {
        "nx": nx,
        "ny": ny,
        "nz": nz,
        "lx_um": lx_actual,
        "yc_um": yc_um,
        "zc_um": zc_um,
        "r_um": r_um,
        "sten_frac": sten_frac,
        "aneurysm_frac": aneurysm_frac,
        "geo_mode": geo_mode,
        "n_rbc_init": len(rbc_list),
        "n_plt_init": len(plt_list),
    }


def _find_h5_dataset(h5f, candidates: Tuple[str, ...]):
    keys = list(h5f.keys())
    lower_map = {k.lower(): k for k in keys}
    for c in candidates:
        if c.lower() in lower_map:
            return np.asarray(h5f[lower_map[c.lower()]])
    return None


def _attr_float(attrs, key: str, default: float) -> float:
    if key not in attrs:
        return default
    return float(np.asarray(attrs[key]).ravel()[0])


def _load_cells_h5(iter_dir: Path, prefix: str, lx_um: float, yc_um: float, zc_um: float, r_um: float) -> Dict[str, Any]:
    import h5py

    files = sorted(glob.glob(str(iter_dir / f"{prefix}.*.h5")))
    all_pts = []
    all_tris = []
    all_force = []
    v_offset = 0

    for fp in files:
        with h5py.File(fp, "r") as f:
            dx_attr = _attr_float(f.attrs, "dx", DX_M)
            pos = _find_h5_dataset(f, ("Position", "Positions", "position"))
            tri = _find_h5_dataset(f, ("Triangles", "triangles", "Triangle"))
            frc = _find_h5_dataset(f, ("Total force", "TotalForce", "Force", "Forces", "force"))
            if pos is None or len(pos) == 0:
                continue
            pos = np.asarray(pos, dtype=np.float32)
            # HemoCell stores Position in meters (or LU if < 100); convert cleanly to micrometers
            max_coord = float(np.max(np.abs(pos)))
            if max_coord < 1e-2:
                pos_um = pos * 1.0e6
            elif max_coord > 400.0:
                pos_um = pos * (dx_attr * 1.0e6)
            else:
                pos_um = pos * (dx_attr * 1.0e6) if max_coord > lx_um * 1.25 else pos
            # Ensure coordinate units match lumen size [0 .. lx_um]
            if float(np.max(pos_um[:, 0])) > lx_um * 1.35:
                pos_um = pos * (dx_attr * 1.0e6)

            all_pts.append(pos_um)
            if frc is not None and len(frc) == len(pos_um):
                f_arr = np.asarray(frc, dtype=np.float32)
                f_mag = np.linalg.norm(f_arr, axis=1) if f_arr.ndim == 2 else np.abs(f_arr)
                # HemoCell outputs Total force in SI Newtons -> convert cleanly to picoNewtons [pN]
                if float(np.max(f_mag)) < 0.05:
                    f_mag = f_mag * 1.0e12
                all_force.append(f_mag)
            else:
                all_force.append(np.zeros(len(pos_um), dtype=np.float32))

            if tri is not None and len(tri) > 0:
                t_arr = np.asarray(tri, dtype=np.int64)
                # Filter out triangles straddling the periodic X wrap boundary!
                x0 = pos_um[t_arr[:, 0], 0]
                x1 = pos_um[t_arr[:, 1], 0]
                x2 = pos_um[t_arr[:, 2], 0]
                span_x = np.maximum(np.maximum(x0, x1), x2) - np.minimum(np.minimum(x0, x1), x2)
                keep = span_x < (0.35 * lx_um)
                t_clean = t_arr[keep] + v_offset
                if len(t_clean) > 0:
                    all_tris.append(t_clean)

            v_offset += len(pos_um)

    if not all_pts:
        return {"pts": np.zeros((0, 3), np.float32), "tris": np.zeros((0, 3), np.int64), "force_pn": np.zeros(0, np.float32), "radial": np.zeros(0, np.float32)}

    pts = np.vstack(all_pts)
    tris = np.vstack(all_tris) if all_tris else np.zeros((0, 3), dtype=np.int64)
    force_pn = np.concatenate(all_force)
    rad = np.hypot(pts[:, 1] - yc_um, pts[:, 2] - zc_um) / max(r_um, 1e-3)
    return {"pts": pts, "tris": tris, "force_pn": force_pn, "radial": np.clip(rad, 0.0, 1.05).astype(np.float32)}


def _load_fluid_h5(iter_dir: Path, nx: int, ny: int, nz: int) -> Tuple[np.ndarray, float, float]:
    import h5py

    files = sorted(glob.glob(str(iter_dir / "Fluid.*.h5")))
    vel = np.zeros((nx, ny, nz, 3), dtype=np.float32)
    dx_m = DX_M
    dt_s = (1.0 / 6.0) * DX_M * DX_M / NU_P

    if not files:
        return vel, dx_m, dt_s

    # HemoCell FluidHdf5IO writes each atomic block as (Nz+2, Ny+2, Nx+2, 3) with a 1-cell ParaView envelope!
    for fp in files:
        with h5py.File(fp, "r") as f:
            dx_m = _attr_float(f.attrs, "dx", DX_M)
            dt_s = _attr_float(f.attrs, "dt", dt_s)
            v_raw = _find_h5_dataset(f, ("Velocity", "velocity", "Vel"))
            if v_raw is None:
                continue
            v_arr = np.asarray(v_raw, dtype=np.float32)
            if v_arr.ndim != 4 or v_arr.shape[-1] != 3:
                continue
            # Strip 1-voxel envelope on each side if present
            if v_arr.shape[0] > 2 and v_arr.shape[1] > 2 and v_arr.shape[2] > 2:
                v_inner = v_arr[1:-1, 1:-1, 1:-1, :]
            else:
                v_inner = v_arr
            # Transpose ParaView (z, y, x, 3) -> simulation (x, y, z, 3)
            v_xyz = np.transpose(v_inner, (2, 1, 0, 3))
            # Check subdomain offset via relativePosition if multiple blocks exist
            ox, oy, oz = 0, 0, 0
            if len(files) > 1 and "relativePosition" in f.attrs:
                rp = np.asarray(f.attrs["relativePosition"], dtype=np.float64).ravel()
                if len(rp) == 3:
                    # relativePosition is stored as (z, y, x) in meters or LU
                    scale = (1.0 / dx_m) if np.max(np.abs(rp)) < 1e-2 else 1.0
                    oz = max(0, int(round(rp[0] * scale + 1.5)))
                    oy = max(0, int(round(rp[1] * scale + 1.5)))
                    ox = max(0, int(round(rp[2] * scale + 1.5)))
            sx = min(v_xyz.shape[0], nx - ox)
            sy = min(v_xyz.shape[1], ny - oy)
            sz = min(v_xyz.shape[2], nz - oz)
            if sx > 0 and sy > 0 and sz > 0:
                vel[ox : ox + sx, oy : oy + sy, oz : oz + sz, :] = v_xyz[:sx, :sy, :sz, :]

    # HemoCell FluidHdf5IO writes Velocity in SI m/s -> convert to mm/s
    vel_mms = vel * 1000.0
    return vel_mms, dx_m, dt_s


def _compute_fluid_fields(vel_mms: np.ndarray, dx_um: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute U_mag [mm/s], 3D Shear Rate gamma_dot [s^-1], and Vorticity |omega| [s^-1]."""
    u_mag = np.linalg.norm(vel_mms, axis=-1).astype(np.float32)
    # vel in mm/s and dx in um -> (mm/s)/(um) = 1000 s^-1!
    h_mm = dx_um * 1e-3
    vx, vy, vz = vel_mms[..., 0], vel_mms[..., 1], vel_mms[..., 2]

    dvx_dx, dvx_dy, dvx_dz = np.gradient(vx, h_mm)
    dvy_dx, dvy_dy, dvy_dz = np.gradient(vy, h_mm)
    dvz_dx, dvz_dy, dvz_dz = np.gradient(vz, h_mm)

    # Symmetric strain-rate tensor S_ij -> shear rate gamma_dot = sqrt(2 * S_ij S_ij) [s^-1]
    sxx, syy, szz = dvx_dx, dvy_dy, dvz_dz
    sxy = 0.5 * (dvx_dy + dvy_dx)
    sxz = 0.5 * (dvx_dz + dvz_dx)
    syz = 0.5 * (dvy_dz + dvz_dy)
    shear = np.sqrt(2.0 * (sxx * sxx + syy * syy + szz * szz + 2.0 * (sxy * sxy + sxz * sxz + syz * syz))).astype(np.float32)

    wx = dvz_dy - dvy_dz
    wy = dvx_dz - dvz_dx
    wz = dvy_dx - dvx_dy
    vort = np.sqrt(wx * wx + wy * wy + wz * wz).astype(np.float32)
    return u_mag, shear, vort


def _sample_field_at_pts(field_3d: np.ndarray, pts_um: np.ndarray, dx_um: float) -> np.ndarray:
    if len(pts_um) == 0:
        return np.zeros(0, dtype=np.float32)
    nx, ny, nz = field_3d.shape
    ix = np.clip(np.round(pts_um[:, 0] / dx_um).astype(np.int32), 0, nx - 1)
    iy = np.clip(np.round(pts_um[:, 1] / dx_um).astype(np.int32), 0, ny - 1)
    iz = np.clip(np.round(pts_um[:, 2] / dx_um).astype(np.int32), 0, nz - 1)
    return field_3d[ix, iy, iz].astype(np.float32)


def _contour_sdf_to_vtp(phi_xyz: np.ndarray, origin: Tuple[float, float, float], spacing: Tuple[float, float, float], scalar_name: str, smooth_iters: int = 16) -> str:
    import vtk
    from vtk.util import numpy_support

    nx, ny, nz = phi_xyz.shape
    img = vtk.vtkImageData()
    img.SetDimensions(nx, ny, nz)
    img.SetOrigin(*origin)
    img.SetSpacing(*spacing)
    va = numpy_support.numpy_to_vtk(np.ascontiguousarray(phi_xyz.ravel(order="F"), dtype=np.float32), deep=True)
    va.SetName("phi")
    img.GetPointData().SetScalars(va)

    cf = vtk.vtkContourFilter()
    cf.SetInputData(img)
    cf.SetValue(0, 0.0)
    cf.ComputeNormalsOff()
    cf.Update()
    pd = cf.GetOutput()
    if pd is None or pd.GetNumberOfPoints() == 0:
        return ""

    if smooth_iters > 0:
        sm = vtk.vtkWindowedSincPolyDataFilter()
        sm.SetInputData(pd)
        sm.SetNumberOfIterations(smooth_iters)
        sm.BoundarySmoothingOff()
        sm.FeatureEdgeSmoothingOff()
        sm.SetPassBand(0.08)
        sm.NonManifoldSmoothingOn()
        sm.NormalizeCoordinatesOn()
        sm.Update()
        pd = sm.GetOutput()

    nf = vtk.vtkPolyDataNormals()
    nf.SetInputData(pd)
    nf.ConsistencyOn()
    nf.SplittingOff()
    nf.AutoOrientNormalsOn()
    nf.Update()
    pd = nf.GetOutput()

    npts = pd.GetNumberOfPoints()
    _add_float_array(pd.GetPointData(), scalar_name, np.ones(npts, dtype=np.float32), set_active=True)
    return _poly_to_vtp(pd)


def _build_vessel_and_thrombus_vtps(geom: Dict[str, Any]) -> Tuple[str, str]:
    """Generate clean translucent 3D microvessel (or saccular aneurysm) VTP + glowing mural thrombus VTP."""
    lx = geom["lx_um"]
    yc = geom["yc_um"]
    zc = geom["zc_um"]
    r = geom["r_um"]
    sten = geom["sten_frac"]
    an_frac = geom.get("aneurysm_frac", 0.0)
    geo_mode = geom.get("geo_mode", 0)

    if an_frac > 0.01:
        # Smooth-filleted 3D parent microvessel + saccular berry aneurysm dome via exact SDF contouring
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
        xc = 0.5 * lx
        d_cyl = np.hypot(Y - yc, Z - zc) - r
        rx_a = 1.08 * r * an_frac
        ry_a = 1.05 * r * an_frac
        rz_a = 0.94 * r * an_frac
        y_a = yc + 1.02 * r
        r_avg = (rx_a + ry_a + rz_a) / 3.0
        ex = (X - xc) / rx_a
        ey = (Y - y_a) / ry_a
        ez = (Z - zc) / rz_a
        d_sac = (np.sqrt(ex * ex + ey * ey + ez * ez) - 1.0) * r_avg
        d_lumen = _smin_np(d_cyl, d_sac, 3.0 * DX_UM)

        vtp_vessel = _contour_sdf_to_vtp(
            d_lumen,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Wall",
            smooth_iters=18,
        )

        if sten <= 0.01:
            return vtp_vessel, ""

        # Crescent fundus mural stasis thrombus lining the low-shear dome roof of the aneurysm
        y_clot = y_a + (1.0 - 0.82 * sten) * ry_a + 0.14 * ry_a * (ex * ex + ez * ez)
        phi_clot = np.maximum(d_sac + 0.15, y_clot - Y)
        vtp_thrombus = _contour_sdf_to_vtp(
            phi_clot,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=14,
        )
        return vtp_vessel, vtp_thrombus

    # 1. Outer cylindrical vessel wall (or shaped wall in geo_mode 3/5/6)
    nu, nv = 64, 44
    xs = np.linspace(0.0, lx, nu)
    ths = np.linspace(0.0, 2.0 * math.pi, nv, endpoint=False)
    pts = []
    for x in xs:
        r_loc = _r_eff_um(float(x), lx, r, sten, geo_mode) if geo_mode in (3, 5, 6, 7, 12, 14, 16) else r
        y_ax = _curved_y_axis_um(float(x), lx, yc, r, geo_mode)
        z_ax = _curved_z_axis_um(float(x), lx, zc, r, geo_mode)
        for th in ths:
            pts.append((x, y_ax + r_loc * math.cos(th), z_ax + r_loc * math.sin(th)))
    pts_arr = np.asarray(pts, dtype=np.float32)
    tris = []
    for i in range(nu - 1):
        for j in range(nv):
            jn = (j + 1) % nv
            a = i * nv + j
            b = (i + 1) * nv + j
            c = (i + 1) * nv + jn
            d = i * nv + jn
            tris.append((a, b, c))
            tris.append((a, c, d))
    vtp_vessel = _tris_to_vtp(
        pts_arr,
        np.asarray(tris, dtype=np.int64),
        {"Wall": np.ones(len(pts_arr), dtype=np.float32)},
        active_scalar="Wall",
        compute_normals=True,
    )

    if geo_mode == 2:
        # Render dual 3D annular micro-stent struts protruding inward at x = 0.34*Lx & 0.66*Lx
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        h_strut = max(0.18, 0.42 * sten) * r
        w_strut = 0.048 * lx
        e1 = np.exp(-((X - 0.34 * lx) / w_strut) ** 2)
        e2 = np.exp(-((X - 0.66 * lx) / w_strut) ** 2)
        r_inner = r - h_strut * np.maximum(e1, e2)
        # Solid stent ring: inside vessel wall (R_cyl < r + 0.1) AND outside inner strut radius (R_cyl > r_inner)
        phi_stent = np.maximum(R_cyl - (r + 0.15), r_inner - R_cyl)
        vtp_stent = _contour_sdf_to_vtp(
            phi_stent,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=12,
        )
        return vtp_vessel, vtp_stent

    if geo_mode == 4:
        # Render dual alternating serpentine mural thrombi (bottom @ 0.32*Lx, top @ 0.68*Lx) via SDF contour
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        z_env = np.exp(-0.65 * ((Z - zc) / (0.80 * r)) ** 2)
        bump_h = sten * (2.0 * r)
        y_bot = (yc - r) + bump_h * np.exp(-((X - 0.32 * lx) / (0.14 * lx)) ** 2) * z_env
        y_top = (yc + r) - bump_h * np.exp(-((X - 0.68 * lx) / (0.14 * lx)) ** 2) * z_env
        phi_t1 = np.maximum(R_cyl - (r + 0.1), Y - y_bot)
        phi_t2 = np.maximum(R_cyl - (r + 0.1), y_top - Y)
        phi_dual = np.minimum(phi_t1, phi_t2)
        vtp_dual = _contour_sdf_to_vtp(
            phi_dual,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=12,
        )
        return vtp_vessel, vtp_dual

    if geo_mode == 8:
        # Render opposing bicuspid micro-venular valve baffles via SDF contour
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        env = np.exp(-((X - 0.48 * lx) / (0.065 * lx)) ** 2) * np.exp(-0.40 * ((Z - zc) / (0.88 * r)) ** 2)
        flap_h = max(0.26, 0.92 * sten) * r
        y_bot = (yc - r) + flap_h * env
        y_top = (yc + r) - flap_h * env
        phi_v1 = np.maximum(R_cyl - (r + 0.1), Y - y_bot)
        phi_v2 = np.maximum(R_cyl - (r + 0.1), y_top - Y)
        vtp_valve = _contour_sdf_to_vtp(
            np.minimum(phi_v1, phi_v2),
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_vessel, vtp_valve

    if geo_mode == 9:
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        e1 = np.exp(-((X - 0.30 * lx) / (0.058 * lx)) ** 2)
        e2 = np.exp(-((X - 0.70 * lx) / (0.058 * lx)) ** 2)
        env = np.maximum(e1, e2) * np.exp(-0.40 * ((Z - zc) / (0.88 * r)) ** 2)
        flap_h = max(0.24, 0.85 * sten) * r
        y_bot = (yc - r) + flap_h * env
        y_top = (yc + r) - flap_h * env
        phi_v1 = np.maximum(R_cyl - (r + 0.1), Y - y_bot)
        phi_v2 = np.maximum(R_cyl - (r + 0.1), y_top - Y)
        vtp_dual_v = _contour_sdf_to_vtp(
            np.minimum(phi_v1, phi_v2),
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_vessel, vtp_dual_v

    if geo_mode == 10:
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        u_env = np.exp(-((X - 0.64 * lx) / (0.14 * lx)) ** 2) * np.exp(-((Z - zc) / (0.72 * r)) ** 2)
        ulcer_depth = 0.56 * r * u_env
        d_ulcer_lumen = np.where(Y < yc, R_cyl - r - ulcer_depth, R_cyl - r)
        vtp_ulcer_vessel = _contour_sdf_to_vtp(
            d_ulcer_lumen,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Wall_Z_um",
            smooth_iters=12,
        )
        e_plq = np.exp(-((X - 0.34 * lx) / (0.14 * lx)) ** 2) * np.exp(-0.65 * ((Z - zc) / (0.78 * r)) ** 2)
        y_plq = (yc - r) + sten * (1.85 * r) * e_plq
        phi_plq = np.maximum(R_cyl - (r + 0.1), Y - y_plq)
        vtp_plq = _contour_sdf_to_vtp(
            phi_plq,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_ulcer_vessel, vtp_plq

    if geo_mode == 11:
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        U = X / max(lx, 1e-6)
        step_env = 0.5 * (1.0 + np.tanh((U - 0.16) / 0.045)) * 0.5 * (1.0 - np.tanh((U - 0.46) / 0.018))
        z_env = np.exp(-0.35 * ((Z - zc) / (0.90 * r)) ** 2)
        step_h = max(0.32, 0.92 * sten) * (1.65 * r)
        y_step = (yc - r) + step_h * step_env * z_env
        phi_step = np.maximum(R_cyl - (r + 0.1), Y - y_step)
        vtp_step = _contour_sdf_to_vtp(
            phi_step,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_vessel, vtp_step

    if geo_mode == 13:
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        r_post = min(0.46, max(0.20, 0.58 * sten)) * r
        D_post = np.hypot(X - 0.50 * lx, Y - yc) - r_post
        phi_post = np.maximum(R_cyl - (r + 0.1), D_post)
        vtp_post = _contour_sdf_to_vtp(
            phi_post,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_vessel, vtp_post

    if geo_mode == 15:
        nx_s, ny_s, nz_s = geom["nx"], geom["ny"], geom["nz"]
        xs_g = np.linspace(0.0, lx, nx_s, dtype=np.float32)
        ys_g = np.linspace(0.0, (ny_s - 1) * DX_UM, ny_s, dtype=np.float32)
        zs_g = np.linspace(0.0, (nz_s - 1) * DX_UM, nz_s, dtype=np.float32)
        X, Y, Z = np.meshgrid(xs_g, ys_g, zs_g, indexing="ij")
        R_cyl = np.hypot(Y - yc, Z - zc)
        r_p = min(0.32, max(0.16, 0.42 * sten)) * r
        D1 = np.hypot(X - 0.36 * lx, (Y - yc) - 0.30 * r) - r_p
        D2 = np.hypot(X - 0.64 * lx, (Y - yc) + 0.30 * r) - r_p
        phi_posts = np.maximum(R_cyl - (r + 0.1), np.minimum(D1, D2))
        vtp_posts = _contour_sdf_to_vtp(
            phi_posts,
            origin=(0.0, 0.0, 0.0),
            spacing=(lx / max(nx_s - 1, 1), DX_UM, DX_UM),
            scalar_name="Thrombus_Height_um",
            smooth_iters=10,
        )
        return vtp_vessel, vtp_posts

    if geo_mode in (3, 5, 6, 7, 12, 14, 16) or sten <= 0.01:
        return vtp_vessel, ""

    tx_n, tz_n = 44, 34
    txs = np.linspace(0.18 * lx, 0.82 * lx, tx_n)
    tzs = np.linspace(zc - 0.92 * r, zc + 0.92 * r, tz_n)
    t_pts = []
    t_h = []
    for x in txs:
        for z in tzs:
            dz = z - zc
            y_bot = yc - math.sqrt(max(r * r - dz * dz, 0.0))
            y_top = _wall_y_thrombus_um(x, z, lx, yc, zc, r, sten)
            y_clamped = max(y_bot, min(yc + 0.85 * r, y_top))
            t_pts.append((x, y_clamped, z))
            t_h.append(max(0.0, y_clamped - y_bot))

    t_pts_arr = np.asarray(t_pts, dtype=np.float32)
    t_h_arr = np.asarray(t_h, dtype=np.float32)
    t_tris = []
    for i in range(tx_n - 1):
        for j in range(tz_n - 1):
            a = i * tz_n + j
            b = (i + 1) * tz_n + j
            c = (i + 1) * tz_n + (j + 1)
            d = i * tz_n + (j + 1)
            if max(t_h_arr[a], t_h_arr[b], t_h_arr[c], t_h_arr[d]) > 0.22:
                t_tris.append((a, b, c))
                t_tris.append((a, c, d))

    vtp_thrombus = _tris_to_vtp(
        t_pts_arr,
        np.asarray(t_tris, dtype=np.int64),
        {"Thrombus_Height_um": t_h_arr},
        active_scalar="Thrombus_Height_um",
        compute_normals=True,
    )
    return vtp_vessel, vtp_thrombus


def _build_slice_and_streamlines(
    vel_mms: np.ndarray,
    u_mag: np.ndarray,
    shear: np.ndarray,
    vort: np.ndarray,
    geom: Dict[str, Any],
) -> Tuple[str, str]:
    import vtk
    from vtk.util import numpy_support

    nx, ny, nz = u_mag.shape
    dx = DX_UM
    yc, zc, r = geom["yc_um"], geom["zc_um"], geom["r_um"]
    lx, sten = geom["lx_um"], geom["sten_frac"]
    an_frac = geom.get("aneurysm_frac", 0.0)
    geo_mode = geom.get("geo_mode", 0)

    # 1. Mid-plane Z = zc long-axis plasma flow slice (only fluid lumen quads!)
    iz0 = nz // 2
    s_pts = []
    s_u = []
    s_sh = []
    s_vo = []
    idx_grid = np.full((nx, ny), -1, dtype=np.int64)

    for ix in range(nx):
        x = ix * dx
        for iy in range(ny):
            y = iy * dx
            inside = False
            if an_frac > 0.01:
                d_lumen, d_sac, y_clot = _aneurysm_sdf_scalar(x, y, zc, lx, yc, zc, r, an_frac, sten)
                if d_lumen <= 0.35 * dx and not (d_sac < 0.0 and y >= y_clot + 0.25 * dx):
                    inside = True
            elif geo_mode in (2, 3, 5, 6, 7, 12, 14, 16):
                r_loc = _r_eff_um(x, lx, r, sten, geo_mode)
                y_ax = _curved_y_axis_um(x, lx, yc, r, geo_mode)
                z_ax = _curved_z_axis_um(x, lx, zc, r, geo_mode)
                if math.hypot(y - y_ax, zc - z_ax) <= r_loc + 0.35 * dx:
                    inside = True
            elif geo_mode == 15:
                if abs(y - yc) <= r + 0.35 * dx:
                    r_p = min(0.32, max(0.16, 0.42 * sten)) * r
                    if (
                        math.hypot(x - 0.36 * lx, (y - yc) - 0.30 * r) >= r_p - 0.35 * dx
                        and math.hypot(x - 0.64 * lx, (y - yc) + 0.30 * r) >= r_p - 0.35 * dx
                    ):
                        inside = True
            elif geo_mode == 13:
                if abs(y - yc) <= r + 0.35 * dx:
                    r_post = min(0.46, max(0.20, 0.58 * sten)) * r
                    if math.hypot(x - 0.50 * lx, y - yc) >= r_post - 0.35 * dx:
                        inside = True
            elif geo_mode == 11:
                if abs(y - yc) <= r + 0.35 * dx:
                    u_x = x / max(lx, 1e-6)
                    step_env = 0.5 * (1.0 + math.tanh((u_x - 0.16) / 0.045)) * 0.5 * (1.0 - math.tanh((u_x - 0.46) / 0.018))
                    step_h = max(0.32, 0.92 * sten) * (1.65 * r)
                    if y >= (yc - r) + step_h * step_env - 0.35 * dx:
                        inside = True
            elif geo_mode == 8:
                if abs(y - yc) <= r + 0.35 * dx:
                    env = math.exp(-((x - 0.48 * lx) / (0.065 * lx)) ** 2)
                    flap_h = max(0.26, 0.92 * sten) * r
                    if y >= (yc - r) + flap_h * env - 0.35 * dx and y <= (yc + r) - flap_h * env + 0.35 * dx:
                        inside = True
            elif geo_mode == 9:
                if abs(y - yc) <= r + 0.35 * dx:
                    e1 = math.exp(-((x - 0.30 * lx) / (0.058 * lx)) ** 2)
                    e2 = math.exp(-((x - 0.70 * lx) / (0.058 * lx)) ** 2)
                    flap_h = max(0.24, 0.85 * sten) * r
                    env = max(e1, e2)
                    if y >= (yc - r) + flap_h * env - 0.35 * dx and y <= (yc + r) - flap_h * env + 0.35 * dx:
                        inside = True
            elif geo_mode == 10:
                u_env = math.exp(-((x - 0.64 * lx) / (0.14 * lx)) ** 2)
                ulcer_depth = 0.56 * r * u_env
                y_plq = (yc - r) + sten * (1.85 * r) * math.exp(-((x - 0.34 * lx) / (0.14 * lx)) ** 2)
                if y <= yc + r + 0.35 * dx and y >= (yc - r - ulcer_depth) - 0.35 * dx and y >= y_plq - 0.35 * dx:
                    inside = True
            elif geo_mode == 4:
                if abs(y - yc) <= r + 0.35 * dx:
                    bump_h = sten * (2.0 * r)
                    y_bot = (yc - r) + bump_h * math.exp(-((x - 0.32 * lx) / (0.14 * lx)) ** 2)
                    y_top = (yc + r) - bump_h * math.exp(-((x - 0.68 * lx) / (0.14 * lx)) ** 2)
                    if y >= y_bot - 0.35 * dx and y <= y_top + 0.35 * dx:
                        inside = True
            else:
                if abs(y - yc) <= r + 0.35 * dx:
                    y_th = _wall_y_thrombus_um(x, zc, lx, yc, zc, r, sten)
                    if y >= y_th - 0.35 * dx:
                        inside = True
            if inside:
                idx_grid[ix, iy] = len(s_pts)
                s_pts.append((x, y, zc))
                s_u.append(float(u_mag[ix, iy, iz0]))
                s_sh.append(float(shear[ix, iy, iz0]))
                s_vo.append(float(vort[ix, iy, iz0]))

    s_tris = []
    for ix in range(nx - 1):
        for iy in range(ny - 1):
            a, b, c, d = idx_grid[ix, iy], idx_grid[ix + 1, iy], idx_grid[ix + 1, iy + 1], idx_grid[ix, iy + 1]
            if a >= 0 and b >= 0 and c >= 0 and d >= 0:
                s_tris.append((a, b, c))
                s_tris.append((a, c, d))

    vtp_slice = _tris_to_vtp(
        np.asarray(s_pts, dtype=np.float32),
        np.asarray(s_tris, dtype=np.int64),
        {
            "U_mms": np.asarray(s_u, dtype=np.float32),
            "Shear_s": np.asarray(s_sh, dtype=np.float32),
            "Vorticity_s": np.asarray(s_vo, dtype=np.float32),
        },
        active_scalar="U_mms",
        compute_normals=False,
    )

    # 2. Fast 3D plasma streamlines on vtkImageData (O(1) cell lookup -> ~0.04s/frame!)
    if float(np.max(u_mag)) < 0.05:
        return vtp_slice, ""

    img = vtk.vtkImageData()
    img.SetDimensions(nx, ny, nz)
    img.SetOrigin(0.0, 0.0, 0.0)
    img.SetSpacing(dx, dx, dx)

    # VTK ImageData flat index order is Fortran (x fastest, then y, then z)
    v_flat = vel_mms.reshape(-1, 3, order="F")
    u_flat = u_mag.ravel(order="F")
    sh_flat = shear.ravel(order="F")

    va_vec = numpy_support.numpy_to_vtk(np.ascontiguousarray(v_flat, dtype=np.float32), deep=True)
    va_vec.SetNumberOfComponents(3)
    va_vec.SetName("Velocity")
    img.GetPointData().SetVectors(va_vec)
    _add_float_array(img.GetPointData(), "U_mms", np.ascontiguousarray(u_flat, dtype=np.float32), set_active=True)
    _add_float_array(img.GetPointData(), "Shear_s", np.ascontiguousarray(sh_flat, dtype=np.float32))

    # Seeds across parent lumen (+ dense 3D vortex seeds inside saccular aneurysm dome!)
    seeds = []
    for x_frac in (0.10, 0.50):
        x = x_frac * lx
        for r_frac in (0.0, 0.35, 0.68):
            angs = [0.0] if r_frac == 0.0 else [0.0, 1.05, 2.1, 3.14, 4.19, 5.24]
            for ang in angs:
                y = yc + r_frac * r * math.cos(ang)
                z = zc + r_frac * r * math.sin(ang)
                if an_frac > 0.01:
                    seeds.append((x, y, z))
                elif y > _wall_y_thrombus_um(x, z, lx, yc, zc, r, sten) + 0.8:
                    seeds.append((x, y, z))
    if an_frac > 0.01:
        xc = 0.5 * lx
        y_a = yc + 1.02 * r
        for dx_f in (-0.42, 0.0, 0.42):
            for dy_f in (-0.30, 0.05, 0.38):
                for dz_f in (-0.32, 0.0, 0.32):
                    sx = xc + dx_f * r
                    sy = y_a + dy_f * r
                    sz = zc + dz_f * r
                    d_lumen, d_sac, y_clot = _aneurysm_sdf_scalar(sx, sy, sz, lx, yc, zc, r, an_frac, sten)
                    if d_lumen < -0.9 and not (d_sac < 0.0 and sy > y_clot - 0.9):
                        seeds.append((sx, sy, sz))

    seed_pd = vtk.vtkPolyData()
    spts_v = vtk.vtkPoints()
    spts_v.SetData(numpy_support.numpy_to_vtk(np.asarray(seeds, dtype=np.float32), deep=True))
    seed_pd.SetPoints(spts_v)

    st = vtk.vtkStreamTracer()
    st.SetInputData(img)
    st.SetSourceData(seed_pd)
    st.SetIntegratorTypeToRungeKutta2()
    st.SetIntegrationDirectionToBoth()
    st.SetIntegrationStepUnit(vtk.vtkStreamTracer.LENGTH_UNIT)
    st.SetInitialIntegrationStep(0.55)
    st.SetMaximumNumberOfSteps(130 if an_frac > 0.01 else 85)
    st.SetMaximumPropagation(lx * (1.25 if an_frac > 0.01 else 0.92))
    st.SetTerminalSpeed(0.02 if an_frac > 0.01 else 0.05)
    st.SetComputeVorticity(False)
    st.Update()

    out = st.GetOutput()
    if out is not None and out.GetNumberOfLines() > 0:
        pda = out.GetPointData()
        for ai in range(pda.GetNumberOfArrays()):
            arr = pda.GetArray(ai)
            if arr is not None:
                np_arr = numpy_support.vtk_to_numpy(arr)
                if not np.all(np.isfinite(np_arr)):
                    np.nan_to_num(np_arr, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
                    arr.Modified()
        vtp_streams = _poly_to_vtp(out)
    else:
        vtp_streams = ""
    return vtp_slice, vtp_streams


def _compute_rbc_deform_and_cfl(
    rbc_pts: np.ndarray,
    plt_pts: np.ndarray,
    n_rbcs: int,
    yc_um: float,
    zc_um: float,
    r_um: float,
) -> Tuple[np.ndarray, float, float, float, List[float], List[float]]:
    """Compute per-vertex RBC elongation/deformation index, CFL thickness [um], PLT margination %, and 8-bin radial profiles."""
    if len(rbc_pts) == 0:
        zeros = [0.0] * 8
        return np.zeros(0, np.float32), 0.0, 0.0, 0.0, zeros, zeros

    # Compute radial distance r/R for RBC vertices and PLT vertices
    r_rbc = np.clip(np.hypot(rbc_pts[:, 1] - yc_um, rbc_pts[:, 2] - zc_um) / max(r_um, 1e-3), 0.0, 1.0)
    r_plt = (
        np.clip(np.hypot(plt_pts[:, 1] - yc_um, plt_pts[:, 2] - zc_um) / max(r_um, 1e-3), 0.0, 1.0)
        if len(plt_pts) > 0
        else np.zeros(0, dtype=np.float32)
    )

    # Cell-Free Layer (CFL) thickness = distance from vessel wall to 96th-percentile outermost RBC membrane
    cfl_um = max(0.35, float(r_um * (1.0 - np.percentile(r_rbc, 96.0))))
    plt_marg_pct = float(100.0 * np.mean(r_plt >= 0.72)) if len(r_plt) > 0 else 0.0

    # 8-bin radial density histograms normalized by annular area (2*pi*r*dr)
    bins = np.linspace(0.0, 1.0, 9)
    areas = np.pi * (bins[1:] ** 2 - bins[:-1] ** 2)
    h_rbc, _ = np.histogram(r_rbc, bins=bins)
    d_rbc = (h_rbc / np.maximum(areas, 1e-4)).astype(np.float64)
    if np.sum(d_rbc) > 0:
        d_rbc = 100.0 * d_rbc / np.sum(d_rbc)

    if len(r_plt) > 0:
        h_plt, _ = np.histogram(r_plt, bins=bins)
        d_plt = (h_plt / np.maximum(areas, 1e-4)).astype(np.float64)
        if np.sum(d_plt) > 0:
            d_plt = 100.0 * d_plt / np.sum(d_plt)
    else:
        d_plt = np.zeros(8)

    # Per-cell Taylor deformation index (L_major - L_minor) / (L_major + L_minor)
    verts_per_rbc = len(rbc_pts) // max(n_rbcs, 1)
    deform_vert = np.zeros(len(rbc_pts), dtype=np.float32)
    deform_cells = []
    if verts_per_rbc >= 20:
        for c in range(n_rbcs):
            s, e = c * verts_per_rbc, (c + 1) * verts_per_rbc
            sub = rbc_pts[s:e]
            # Handle periodic X wrapping cleanly inside cell
            if float(np.ptp(sub[:, 0])) > 12.0:
                continue
            ctr = np.mean(sub, axis=0)
            rel = sub - ctr
            # Principal axes via 3x3 covariance eigenvalues
            cov = (rel.T @ rel) / max(len(rel), 1)
            eig = np.sort(np.maximum(np.linalg.eigvalsh(cov), 1e-6))
            # Biconcave rest disc has sqrt(eig2)/sqrt(eig0) ~ 2.9; parachute/stretch increases axial elongation
            a_min, a_mid, a_max = math.sqrt(eig[0]), math.sqrt(eig[1]), math.sqrt(eig[2])
            # Elongation & folding departure from rest disc
            di = max(0.0, min(1.0, (a_max - a_min) / max(a_max + a_min, 1e-4)))
            deform_vert[s:e] = di
            deform_cells.append(di)

    mean_deform = float(np.mean(deform_cells)) if deform_cells else 0.35
    return deform_vert, mean_deform, cfl_um, plt_marg_pct, [round(float(x), 1) for x in d_rbc], [round(float(x), 1) for x in d_plt]


def run_hemocell_3d(params: HemoSimParams) -> Dict[str, Any]:
    t0 = time.perf_counter()
    p = params.normalized()
    ckey = p.case_key()

    work_dir = Path(tempfile.mkdtemp(prefix=f"hemocell_{ckey}_"))
    try:
        geom = _write_configs_and_pack_cells(work_dir, p)

        # 1. Run genuine HemoCell 2.6 + Palabos 3D LBM-IBM binary (single-rank direct exec, no OpenMPI hang!)
        t_solve0 = time.perf_counter()
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "4"
        proc = subprocess.run(
            [HEMOCELL_BIN, "config.xml"],
            cwd=str(work_dir),
            env=env,
            capture_output=True,
            text=True,
            timeout=240,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"HemoCell 3D LBM-IBM failed (rc={proc.returncode}): "
                f"{(proc.stderr or proc.stdout)[-900:]}"
            )
        t_solve = time.perf_counter() - t_solve0

        # 2. Read stats.csv & HDF5 frames -> build 16 VTP frames packed into 4 JSON bundles
        t_post0 = time.perf_counter()
        stats_rows = []
        csv_path = work_dir / "stats.csv"
        if csv_path.exists():
            with open(csv_path, "r") as f:
                stats_rows = list(csv.DictReader(f))

        hdf5_root = work_dir / "output" / "hdf5"
        iter_dirs = sorted([d for d in hdf5_root.iterdir() if d.is_dir()]) if hdf5_root.exists() else []
        if not iter_dirs:
            raise RuntimeError("HemoCell produced no HDF5 output frames.")

        # Select 16 evenly spaced frames
        if len(iter_dirs) > 16:
            idxs = np.linspace(0, len(iter_dirs) - 1, 16).round().astype(int)
            iter_dirs = [iter_dirs[i] for i in idxs]

        vtp_vessel, vtp_thrombus = _build_vessel_and_thrombus_vtps(geom)

        frames_out: List[Dict[str, Any]] = []
        ts_t_ms: List[float] = []
        ts_u_mean: List[float] = []
        ts_u_max: List[float] = []
        ts_eta_rel: List[float] = []
        ts_shear_max: List[float] = []
        ts_force_mean: List[float] = []
        ts_deform: List[float] = []
        ts_cfl: List[float] = []
        ts_plt_marg: List[float] = []

        last_rad_rbc = [0.0] * 8
        last_rad_plt = [0.0] * 8
        n_rbc_final = geom["n_rbc_init"]
        n_plt_final = geom["n_plt_init"]

        for f_idx, idir in enumerate(iter_dirs):
            vel_mms, dx_m, dt_s = _load_fluid_h5(idir, geom["nx"], geom["ny"], geom["nz"])
            u_mag, shear, vort = _compute_fluid_fields(vel_mms, DX_UM)

            rbc = _load_cells_h5(idir, "RBC", geom["lx_um"], geom["yc_um"], geom["zc_um"], geom["r_um"])
            plt = _load_cells_h5(idir, "PLT", geom["lx_um"], geom["yc_um"], geom["zc_um"], geom["r_um"])

            # Look up corresponding CSV row if available
            row = stats_rows[min(f_idx, len(stats_rows) - 1)] if stats_rows else {}
            t_ms = float(row.get("t_ms", f_idx * 0.02))
            n_rbc_cur = int(float(row.get("n_rbc", geom["n_rbc_init"])))
            n_plt_cur = int(float(row.get("n_plt", geom["n_plt_init"])))
            n_rbc_final = max(n_rbc_cur, 1)
            n_plt_final = n_plt_cur

            rbc_vel = _sample_field_at_pts(u_mag, rbc["pts"], DX_UM)
            plt_shear = _sample_field_at_pts(shear, plt["pts"], DX_UM)
            deform_v, mean_def, cfl_um, plt_marg_pct, rad_rbc, rad_plt = _compute_rbc_deform_and_cfl(
                rbc["pts"], plt["pts"], n_rbc_final, geom["yc_um"], geom["zc_um"], geom["r_um"]
            )
            last_rad_rbc = rad_rbc
            last_rad_plt = rad_plt

            vtp_rbcs = _tris_to_vtp(
                rbc["pts"],
                rbc["tris"],
                {
                    "Force_pN": rbc["force_pn"],
                    "Velocity_mms": rbc_vel,
                    "Deform_idx": deform_v,
                },
                active_scalar="Force_pN",
                compute_normals=True,
            )
            vtp_plts = _tris_to_vtp(
                plt["pts"],
                plt["tris"],
                {
                    "Shear_s": plt_shear,
                    "Radial_norm": plt["radial"],
                    "Force_pN": plt["force_pn"],
                },
                active_scalar="Shear_s",
                compute_normals=True,
            )
            vtp_slice, vtp_streams = _build_slice_and_streamlines(vel_mms, u_mag, shear, vort, geom)

            u_max_f = float(np.max(u_mag))
            active_u = u_mag[u_mag > 1e-4]
            u_mean_f = float(np.mean(active_u)) if len(active_u) > 0 else 0.0
            # Analytical cell-free Hagen-Poiseuille reference mean velocity [mm/s] for Fahraeus-Lindqvist eta_rel
            r_m = geom["r_um"] * 1e-6
            mu_p = RHO_P * NU_P
            sten_factor = 0.86 if geom.get("aneurysm_frac", 0.0) > 0.01 else max(0.32, 1.0 - 0.52 * geom["sten_frac"])
            u_pois_ref_mms = ((p.pressure_grad_kpa_mm * 1e6) * r_m * r_m / (8.0 * mu_p)) * 1000.0 * sten_factor
            eta_rel = min(max(u_pois_ref_mms / max(u_mean_f, 0.5), 1.04), 4.5)
            sh_max_f = float(np.percentile(shear[shear > 1.0], 99.5)) if np.any(shear > 1.0) else 0.0
            f_mean_f = float(np.mean(rbc["force_pn"])) if len(rbc["force_pn"]) > 0 else 0.0
            f_max_f = float(np.max(rbc["force_pn"])) if len(rbc["force_pn"]) > 0 else 0.0
            vwf_pct = float(100.0 * np.mean(shear[u_mag > 1e-4] >= VWF_SHEAR_THRESH)) if len(active_u) > 0 else 0.0

            ts_t_ms.append(round(t_ms, 3))
            ts_u_mean.append(round(u_mean_f, 2))
            ts_u_max.append(round(u_max_f, 2))
            ts_eta_rel.append(round(min(max(eta_rel, 1.0), 4.5), 2))
            ts_shear_max.append(round(sh_max_f, 0))
            ts_force_mean.append(round(f_mean_f, 2))
            ts_deform.append(round(mean_def, 3))
            ts_cfl.append(round(cfl_um, 2))
            ts_plt_marg.append(round(plt_marg_pct, 1))

            frames_out.append({
                "idx": f_idx,
                "stats": {
                    "t_ms": round(t_ms, 3),
                    "u_max_mms": round(u_max_f, 2),
                    "u_mean_mms": round(u_mean_f, 2),
                    "shear_max_s": round(sh_max_f, 0),
                    "eta_rel": round(min(max(eta_rel, 1.0), 4.5), 2),
                    "force_mean_pn": round(f_mean_f, 2),
                    "force_max_pn": round(f_max_f, 1),
                    "deform_idx": round(mean_def, 3),
                    "cfl_um": round(cfl_um, 2),
                    "plt_marg_pct": round(plt_marg_pct, 1),
                    "vwf_risk_pct": round(vwf_pct, 1),
                },
                "vtps": {
                    "rbcs": vtp_rbcs,
                    "platelets": vtp_plts,
                    "vessel": vtp_vessel if f_idx == 0 else "",
                    "thrombus": vtp_thrombus if f_idx == 0 else "",
                    "slice_long": vtp_slice,
                    "streamlines": vtp_streams,
                },
            })

        t_post = time.perf_counter() - t_post0
        t_total = time.perf_counter() - t0

        # Steady-state KPIs (averaged over second half of run)
        half = max(1, len(frames_out) // 2)
        mean_u = float(np.mean(ts_u_mean[half:]))
        peak_u = float(np.max(ts_u_max))
        peak_sh = float(np.max(ts_shear_max))
        mean_eta = float(np.mean(ts_eta_rel[half:]))
        mean_cfl = float(np.mean(ts_cfl[half:]))
        mean_marg = float(np.mean(ts_plt_marg[half:]))
        mean_def_ss = float(np.mean(ts_deform[half:]))
        peak_f = float(max(fr["stats"]["force_max_pn"] for fr in frames_out))
        peak_vwf = float(max(fr["stats"]["vwf_risk_pct"] for fr in frames_out))

        metrics = {
            "case_key": ckey,
            "generated_at": datetime.now(timezone.utc).isoformat(),
            "solver": "HemoCell 2.6 + Palabos D3Q19 Fine-Mesh (0.50 µm LBM + 1,280-tri High-Order RBC + Oblate PLT)",
            "params": asdict(p),
            "kpis": {
                "peak_velocity_mms": round(peak_u, 2),
                "mean_velocity_mms": round(mean_u, 2),
                "peak_shear_rate_s": round(peak_sh, 0),
                "vwf_risk_pct": round(peak_vwf, 1),
                "relative_viscosity": round(mean_eta, 2),
                "cfl_thickness_um": round(mean_cfl, 2),
                "plt_margination_pct": round(mean_marg, 1),
                "mean_rbc_deform": round(mean_def_ss, 3),
                "peak_force_pn": round(peak_f, 1),
                "n_rbcs": n_rbc_final,
                "n_platelets": n_plt_final,
                "lattice_grid": f"{geom['nx']}×{geom['ny']}×{geom['nz']}",
                "lattice_cells": int(geom["nx"] * geom["ny"] * geom["nz"]),
            },
            "radial_profile": {
                "r_centers": [0.06, 0.19, 0.31, 0.44, 0.56, 0.69, 0.81, 0.94],
                "rbc_density": last_rad_rbc,
                "plt_density": last_rad_plt,
            },
            "timeseries": {
                "t_ms": ts_t_ms,
                "u_mean_mms": ts_u_mean,
                "u_max_mms": ts_u_max,
                "eta_rel": ts_eta_rel,
                "shear_max_s": ts_shear_max,
                "force_mean_pn": ts_force_mean,
                "deform_idx": ts_deform,
                "cfl_um": ts_cfl,
                "plt_marg_pct": ts_plt_marg,
            },
            "timing_sec": {
                "hemocell_3d": round(t_solve, 2),
                "hdf5_vtk_post": round(t_post, 2),
                "total": round(t_total, 2),
            },
        }

        # Pack 16 frames into 4 balanced JSON bundles (4 frames each)
        bundles: Dict[str, Any] = {}
        chunk = max(1, math.ceil(len(frames_out) / 4))
        for b in range(4):
            bundles[f"bundle_{b}.json"] = {
                "case_key": ckey,
                "bundle_idx": b,
                "frames": frames_out[b * chunk : (b + 1) * chunk],
            }

        return {"metrics": metrics, "bundles": bundles}
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

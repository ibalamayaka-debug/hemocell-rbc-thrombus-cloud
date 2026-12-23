"""
Modal Serverless Engine for HemoCell 2.6 + Palabos 3D Capillary RBC & Thrombosis Microscale Solver.
Compiles genuine `UvaCsl/HemoCell` + patched `Palabos` D3Q19 LBM-IBM in a cached base layer,
then compiles `/opt/hemocell/bin/micro_blood_3d` in a fast upper layer.
"""

import os
from pathlib import Path

import modal

app = modal.App("hemocell-rbc-thrombus-3d")

HERE = Path(__file__).parent

image = (
    modal.Image.from_registry("ubuntu:22.04", add_python="3.11")
    .run_commands(
        "apt-get update && "
        "DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "
        "build-essential cmake ninja-build git wget ca-certificates "
        "libopenmpi-dev openmpi-bin libhdf5-openmpi-dev libhdf5-dev && "
        "rm -rf /var/lib/apt/lists/*"
    )
    .add_local_file(str(HERE / "build_hemocell_base.sh"), "/tmp/build_hemocell_base.sh", copy=True)
    .run_commands("bash /tmp/build_hemocell_base.sh && rm -f /tmp/build_hemocell_base.sh")
    .run_commands("mkdir -p /opt/hemocell/examples/micro_blood_3d")
    .add_local_file(
        str(HERE / "micro_blood_3d_CMakeLists.txt"),
        "/opt/hemocell/examples/micro_blood_3d/CMakeLists.txt",
        copy=True,
    )
    .add_local_file(
        str(HERE / "micro_blood_3d.cpp"),
        "/opt/hemocell/examples/micro_blood_3d/micro_blood_3d.cpp",
        copy=True,
    )
    .run_commands(
        "grep -q 'micro_blood_3d' /opt/hemocell/examples/CMakeLists.txt || "
        "echo 'add_subdirectory(\"micro_blood_3d\")' >> /opt/hemocell/examples/CMakeLists.txt && "
        "cd /opt/hemocell/build && "
        "cmake -GNinja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DHDF5_PREFER_PARALLEL=ON /opt/hemocell && "
        "ninja -j6 micro_blood_3d && "
        "ls -lh /opt/hemocell/bin/micro_blood_3d"
    )
    .pip_install("numpy", "h5py", "vtk", "fastapi", "uvicorn")
    .add_local_file(str(HERE / "hemocell_solver.py"), "/app/hemocell_solver.py", copy=True)
)


@app.function(
    image=image,
    cpu=12.0,
    memory=16384,
    timeout=360,
    scaledown_window=60,
    secrets=[modal.Secret.from_name("pipe-calc3d-secrets")],
)
@modal.asgi_app()
def fastapi_app():
    import sys

    sys.path.insert(0, "/app")
    from fastapi import Body, FastAPI, Header, HTTPException
    from hemocell_solver import HemoSimParams, run_hemocell_3d

    web_app = FastAPI(title="3D Capillary RBC & Thrombosis Microscale FSI — HemoCell 2.6 + Palabos")

    @web_app.get("/health")
    def health():
        return {
            "status": "ok",
            "rev": "v17-dld-bilobed",
            "engine": "HemoCell-2.6-Palabos-D3Q19-0.50um-1280tri-RBC-MultiGeo-3D",
            "scenarios": [
                "dual_pillar_microfilter",
                "bilobed_micro_aneurysm",
                "bifurcating_capillary_pinch",
                "beaded_fmd_microvessel",
                "backward_step_recirc",
                "spiral_micro_coil",
                "double_venular_valve",
                "eccentric_plaque_ulcer",
                "fusiform_micro_aneurysm",
                "venular_micro_valve",
                "vasospasm_focal",
                "curved_arteriole_dean",
                "tandem_micro_thrombi",
                "polycythemia_sludge",
                "stent_strut_thrombus",
                "concentric_venturi_hemolysis",
                "malaria_microembolism",
                "micro_aneurysm_stasis",
                "stenosis_thrombus",
                "arteriole_margination",
                "capillary_parachute",
                "sickle_stiff_rbc",
            ],
        }

    @web_app.post("/simulate")
    def simulate(payload: dict = Body(...), authorization: str | None = Header(default=None)):
        expected = os.environ.get("COMPUTE_AUTH_TOKEN", "")
        if expected and (not authorization or authorization != f"Bearer {expected}"):
            raise HTTPException(status_code=401, detail="Unauthorized")
        try:
            params = HemoSimParams(
                scenario=str(payload.get("scenario", "stenosis_thrombus")),
                vessel_diameter_um=float(payload.get("vessel_diameter_um", 22.0)),
                hematocrit_pct=float(payload.get("hematocrit_pct", 22.0)),
                pressure_grad_kpa_mm=float(payload.get("pressure_grad_kpa_mm", 2.4)),
                rbc_stiffness_scale=float(payload.get("rbc_stiffness_scale", 1.0)),
                stenosis_pct=float(payload.get("stenosis_pct", 42.0)),
            )
            return run_hemocell_3d(params)
        except Exception as exc:
            import traceback
            raise HTTPException(status_code=500, detail=f"{exc}\n{traceback.format_exc()[-900:]}")

    return web_app

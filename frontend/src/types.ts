export type ScenarioMode =
  | 'micro_aneurysm_stasis'
  | 'stent_strut_thrombus'
  | 'concentric_venturi_hemolysis'
  | 'malaria_microembolism'
  | 'tandem_micro_thrombi'
  | 'polycythemia_sludge'
  | 'vasospasm_focal'
  | 'curved_arteriole_dean'
  | 'fusiform_micro_aneurysm'
  | 'venular_micro_valve'
  | 'double_venular_valve'
  | 'eccentric_plaque_ulcer'
  | 'backward_step_recirc'
  | 'spiral_micro_coil'
  | 'bifurcating_capillary_pinch'
  | 'beaded_fmd_microvessel'
  | 'dual_pillar_microfilter'
  | 'bilobed_micro_aneurysm'
  | 'stenosis_thrombus'
  | 'arteriole_margination'
  | 'capillary_parachute'
  | 'sickle_stiff_rbc';

export type RbcFieldId = 'Force_pN' | 'Velocity_mms' | 'Deform_idx';
export type FluidFieldId = 'U_mms' | 'Shear_s' | 'Vorticity_s';
export type PaletteId = 'blood' | 'shear_vwf' | 'viridis' | 'coolwarm';

export interface HemoSimParams {
  scenario: ScenarioMode;
  vessel_diameter_um: number;
  hematocrit_pct: number;
  pressure_grad_kpa_mm: number;
  rbc_stiffness_scale: number;
  stenosis_pct: number;
}

export interface HemoFrameStats {
  t_ms: number;
  u_max_mms: number;
  u_mean_mms: number;
  shear_max_s: number;
  eta_rel: number;
  force_mean_pn: number;
  force_max_pn: number;
  deform_idx: number;
  cfl_um: number;
  plt_marg_pct: number;
  vwf_risk_pct: number;
}

export interface HemoFrameData {
  idx: number;
  stats: HemoFrameStats;
  vtps: {
    rbcs: string;
    platelets: string;
    vessel: string;
    thrombus: string;
    slice_long: string;
    streamlines: string;
  };
}

export interface HemoSimMetrics {
  case_key: string;
  generated_at: string;
  solver: string;
  params: HemoSimParams;
  kpis: {
    peak_velocity_mms: number;
    mean_velocity_mms: number;
    peak_shear_rate_s: number;
    vwf_risk_pct: number;
    relative_viscosity: number;
    cfl_thickness_um: number;
    plt_margination_pct: number;
    mean_rbc_deform: number;
    peak_force_pn: number;
    n_rbcs: number;
    n_platelets: number;
    lattice_grid: string;
    lattice_cells: number;
  };
  radial_profile: {
    r_centers: number[];
    rbc_density: number[];
    plt_density: number[];
  };
  timeseries: {
    t_ms: number[];
    u_mean_mms: number[];
    u_max_mms: number[];
    eta_rel: number[];
    shear_max_s: number[];
    force_mean_pn: number[];
    deform_idx: number[];
    cfl_um: number[];
    plt_marg_pct: number[];
  };
  timing_sec: {
    hemocell_3d: number;
    hdf5_vtk_post: number;
    total: number;
  };
}

export interface HemoSimResponse {
  status: string;
  cached: boolean;
  backend: string;
  case_key: string;
  metrics: HemoSimMetrics;
  urls: {
    metrics: string;
    bundles: string[];
  };
}

// ============================================================================
// Genuine HemoCell 2.6 + Palabos 3D Microcirculation, RBC Deformation &
// Mural Thrombosis LBM-IBM Solver (`micro_blood_3d`)
//
// Physics (University of Amsterdam HemoCell / Zavodszky et al. 2017):
//   - 3D D3Q19 Lattice Boltzmann plasma flow (`GuoExternalForceBGKdynamics`)
//   - Immersed Boundary Method (IBM) two-way fluid-membrane coupling
//   - High-order deformable biconcave RBCs (`RbcHighOrderModel`, RBC_FROM_SPHERE)
//   - Deformable oblate ellipsoidal Platelets (`PltSimpleModel`, ELLIPSOID_FROM_SPHERE)
//   - Parametric analytical cylindrical microvessel + asymmetric mural platelet
//     thrombus stenosis (`BounceBack` solid voxels, periodic X flow)
//   - Cell-cell repulsion + solid wall clearance + HDF5 3D fluid & cell exports
// ============================================================================

#include "cellInfo.h"
#include "fluidInfo.h"
#include "hemocell.h"
#include "particleInfo.h"
#include "pltSimpleModel.h"
#include "rbcHighOrderModel.h"

#include "palabos3D.h"
#include "palabos3D.hh"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

typedef double T;
using namespace hemo;

namespace
{
  // Smooth minimum for anatomically filleted aneurysm-neck union
  inline double smin(double a, double b, double k)
  {
    const double h = std::max(k - std::abs(a - b), 0.0) / k;
    return std::min(a, b) - h * h * k * 0.25;
  }

  // Analytical cylindrical microvessel with optional:
  //   geo_mode == 0: asymmetric mural platelet-fibrin thrombus bulge
  //   geo_mode == 1: 3D saccular micro-aneurysm dome + low-shear fundus stasis clot
  //   geo_mode == 2: dual 3D annular micro-stent struts protruding into lumen (in-stent thrombosis wake)
  //   geo_mode == 3: 360-deg symmetric concentric hourglass Venturi stenosis (RBC hemolysis shear jet)
  class MicroVesselThrombusDomain3D : public plb::DomainFunctional3D
  {
  public:
    MicroVesselThrombusDomain3D(plint nx_, plint ny_, plint nz_,
                                double radius_lu_, double stenosis_frac_,
                                double aneurysm_frac_, double yc_lu_, int geo_mode_)
      : nx(nx_)
      , ny(ny_)
      , nz(nz_)
      , radius_lu(radius_lu_)
      , stenosis_frac(stenosis_frac_)
      , aneurysm_frac(aneurysm_frac_)
      , yc(yc_lu_)
      , zc(0.5 * (nz_ - 1))
      , xc(0.5 * (nx_ - 1))
      , geo_mode(geo_mode_)
    {}

    bool operator()(plint x, plint y, plint z) const override
    {
      const double dx = static_cast<double>(x) - xc;
      const double dy = static_cast<double>(y) - yc;
      const double dz = static_cast<double>(z) - zc;
      const double r_cyl = std::sqrt(dy * dy + dz * dz);
      const double d_cyl = r_cyl - radius_lu;

      if (geo_mode == 1 || aneurysm_frac > 0.01)
      {
        const double rx_a = 1.08 * radius_lu * aneurysm_frac;
        const double ry_a = 1.05 * radius_lu * aneurysm_frac;
        const double rz_a = 0.94 * radius_lu * aneurysm_frac;
        const double y_a  = yc + 1.02 * radius_lu;
        const double r_avg = (rx_a + ry_a + rz_a) / 3.0;
        const double ex = dx / rx_a;
        const double ey = (static_cast<double>(y) - y_a) / ry_a;
        const double ez = dz / rz_a;
        const double d_sac = (std::sqrt(ex * ex + ey * ey + ez * ez) - 1.0) * r_avg;
        const double d_lumen = smin(d_cyl, d_sac, 3.0);

        if (d_lumen >= 0.0)
          return true;

        // Intra-aneurysmal low-shear fundus mural thrombus cap at the dome roof
        if (stenosis_frac > 0.01)
        {
          const double y_clot = y_a + (1.0 - 0.82 * stenosis_frac) * ry_a
                                + 0.14 * ry_a * (ex * ex + ez * ez);
          if (static_cast<double>(y) >= y_clot && d_sac < 0.0)
            return true;
        }
        return false;
      }

      if (geo_mode == 2)
      {
        // Dual 3D annular micro-stent struts protruding inward from vessel wall at x = 0.34*nx & 0.66*nx
        if (d_cyl >= 0.0)
          return true;
        const double h_strut = std::max(0.18, 0.42 * stenosis_frac) * radius_lu;
        const double w_strut = 0.048 * static_cast<double>(nx);
        const double x1 = 0.34 * static_cast<double>(nx);
        const double x2 = 0.66 * static_cast<double>(nx);
        const double e1 = std::exp(-std::pow((static_cast<double>(x) - x1) / w_strut, 2.0));
        const double e2 = std::exp(-std::pow((static_cast<double>(x) - x2) / w_strut, 2.0));
        const double r_eff = radius_lu - h_strut * std::max(e1, e2);
        return (r_cyl >= r_eff);
      }

      if (geo_mode == 3)
      {
        // 360-deg symmetric concentric hourglass Venturi stenosis -> ultra-high-shear RBC hemolysis jet!
        const double x_rel = dx / (0.20 * static_cast<double>(nx));
        const double env   = std::exp(-x_rel * x_rel);
        const double r_eff = radius_lu * (1.0 - 0.92 * stenosis_frac * env);
        return (r_cyl >= r_eff);
      }

      if (geo_mode == 4)
      {
        // Dual alternating tandem mural thrombi (bottom wall @ 0.32*nx, top wall @ 0.68*nx) -> S-curve serpentine slalom!
        if (d_cyl >= 0.0)
          return true;
        const double z_rel = dz / (0.80 * radius_lu);
        const double z_env = std::exp(-0.65 * z_rel * z_rel);
        const double bump_h = stenosis_frac * (2.0 * radius_lu);
        const double x1_rel = (static_cast<double>(x) - 0.32 * static_cast<double>(nx)) / (0.14 * static_cast<double>(nx));
        const double x2_rel = (static_cast<double>(x) - 0.68 * static_cast<double>(nx)) / (0.14 * static_cast<double>(nx));
        const double y_bot = (yc - radius_lu) + bump_h * std::exp(-x1_rel * x1_rel) * z_env;
        const double y_top = (yc + radius_lu) - bump_h * std::exp(-x2_rel * x2_rel) * z_env;
        if (static_cast<double>(y) <= y_bot || static_cast<double>(y) >= y_top)
          return true;
        return false;
      }

      if (geo_mode == 5)
      {
        // Acute muscular arteriolar vasospasm: elongated flat-top super-Gaussian smooth constriction tunnel!
        const double x_rel = dx / (0.26 * static_cast<double>(nx));
        const double x2 = x_rel * x_rel;
        const double env = std::exp(-x2 * x2);
        const double r_eff = radius_lu * (1.0 - 0.78 * stenosis_frac * env);
        return (r_cyl >= r_eff);
      }

      if (geo_mode == 6)
      {
        // Periodic tortuous curved micro-arteriole (y_axis(x) = yc + 0.28*R*sin(2*pi*x/nx)) -> centrifugal RBC skewing!
        const double amp = 0.28 * radius_lu;
        const double y_ax = yc + amp * std::sin(2.0 * 3.14159265358979323846 * static_cast<double>(x) / static_cast<double>(nx));
        const double dy_c = static_cast<double>(y) - y_ax;
        const double r_curv = std::sqrt(dy_c * dy_c + dz * dz);
        double r_eff = radius_lu;
        if (stenosis_frac > 0.01)
        {
          const double x_p = (static_cast<double>(x) - 0.25 * static_cast<double>(nx)) / (0.16 * static_cast<double>(nx));
          r_eff = radius_lu * (1.0 - 0.45 * stenosis_frac * std::exp(-x_p * x_p));
        }
        return (r_curv >= r_eff);
      }

      if (geo_mode == 7)
      {
        // 360-deg symmetric fusiform micro-aneurysm barrel bulge -> slow annular plasma pocket around RBC core jet!
        const double x_rel = dx / (0.22 * static_cast<double>(nx));
        const double env = std::exp(-x_rel * x_rel);
        const double r_eff = radius_lu * (1.0 + std::max(0.28, 0.95 * stenosis_frac) * env);
        return (r_cyl >= r_eff);
      }

      if (geo_mode == 8)
      {
        // Micro-venular bicuspid valve orifice: opposing top & bottom thin leaflet baffles creating central slit jet!
        if (d_cyl >= 0.0)
          return true;
        const double x_v = (static_cast<double>(x) - 0.48 * static_cast<double>(nx)) / (0.065 * static_cast<double>(nx));
        const double z_rel = dz / (0.88 * radius_lu);
        const double env = std::exp(-x_v * x_v) * std::exp(-0.40 * z_rel * z_rel);
        const double flap_h = std::max(0.26, 0.92 * stenosis_frac) * radius_lu;
        const double y_bot = (yc - radius_lu) + flap_h * env;
        const double y_top = (yc + radius_lu) - flap_h * env;
        if (static_cast<double>(y) <= y_bot || static_cast<double>(y) >= y_top)
          return true;
        return false;
      }

      if (geo_mode == 9)
      {
        // Tandem dual micro-venular valve cascade (opposing bicuspid valve pairs at 0.30*nx and 0.70*nx) -> inter-valve recirculation!
        if (d_cyl >= 0.0)
          return true;
        const double x1 = (static_cast<double>(x) - 0.30 * static_cast<double>(nx)) / (0.058 * static_cast<double>(nx));
        const double x2 = (static_cast<double>(x) - 0.70 * static_cast<double>(nx)) / (0.058 * static_cast<double>(nx));
        const double z_rel = dz / (0.88 * radius_lu);
        const double z_env = std::exp(-0.40 * z_rel * z_rel);
        const double env = std::max(std::exp(-x1 * x1), std::exp(-x2 * x2)) * z_env;
        const double flap_h = std::max(0.24, 0.85 * stenosis_frac) * radius_lu;
        const double y_bot = (yc - radius_lu) + flap_h * env;
        const double y_top = (yc + radius_lu) - flap_h * env;
        if (static_cast<double>(y) <= y_bot || static_cast<double>(y) >= y_top)
          return true;
        return false;
      }

      if (geo_mode == 10)
      {
        // Ruptured/ulcerated microvascular plaque: proximal mural stenosis (0.34*nx) + distal bottom-wall ulcer crater (0.64*nx)
        const double x_u = (static_cast<double>(x) - 0.64 * static_cast<double>(nx)) / (0.14 * static_cast<double>(nx));
        const double z_u = dz / (0.72 * radius_lu);
        const double u_env = std::exp(-x_u * x_u) * std::exp(-z_u * z_u);
        const double ulcer_depth = 0.56 * radius_lu * u_env;
        // Bottom wall expands downward into ulcer crater
        const double y_floor = (yc - radius_lu) - ulcer_depth;
        if (static_cast<double>(y) < yc && std::abs(dz) < 0.82 * radius_lu)
        {
          if (static_cast<double>(y) >= y_floor && d_cyl < ulcer_depth)
          {
            // Check proximal stenosis bulge
            const double x_s = (static_cast<double>(x) - 0.34 * static_cast<double>(nx)) / (0.14 * static_cast<double>(nx));
            const double z_s = dz / (0.78 * radius_lu);
            const double bump_h = stenosis_frac * (1.85 * radius_lu);
            const double y_plq = (yc - radius_lu) + bump_h * std::exp(-x_s * x_s) * std::exp(-0.65 * z_s * z_s);
            if (static_cast<double>(y) <= y_plq)
              return true;
            return false;
          }
        }
        if (d_cyl >= 0.0)
          return true;
        const double x_s = (static_cast<double>(x) - 0.34 * static_cast<double>(nx)) / (0.14 * static_cast<double>(nx));
        const double z_s = dz / (0.78 * radius_lu);
        const double bump_h = stenosis_frac * (1.85 * radius_lu);
        const double y_plq = (yc - radius_lu) + bump_h * std::exp(-x_s * x_s) * std::exp(-0.65 * z_s * z_s);
        if (static_cast<double>(y) <= y_plq)
          return true;
        return false;
      }

      if (geo_mode == 11)
      {
        // Microfluidic backward-facing step sudden expansion (narrow throat 0.14..0.46*nx -> sharp drop at 0.46*nx!)
        if (d_cyl >= 0.0)
          return true;
        const double u = static_cast<double>(x) / static_cast<double>(nx);
        const double rise = 0.5 * (1.0 + std::tanh((u - 0.16) / 0.045));
        const double drop = 0.5 * (1.0 - std::tanh((u - 0.46) / 0.018));
        const double step_env = rise * drop;
        const double z_env = std::exp(-0.35 * std::pow(dz / (0.90 * radius_lu), 2.0));
        const double step_h = std::max(0.32, 0.92 * stenosis_frac) * (1.65 * radius_lu);
        const double y_step = (yc - radius_lu) + step_h * step_env * z_env;
        if (static_cast<double>(y) <= y_step)
          return true;
        return false;
      }

      if (geo_mode == 12)
      {
        // 3D Out-of-Plane Helical Micro-Arteriole Coil (periodic 3D spiral centerline -> swirling Dean plasma flow!)
        const double phi = 2.0 * 3.14159265358979323846 * static_cast<double>(x) / static_cast<double>(nx);
        const double amp = 0.24 * radius_lu;
        const double y_ax = yc + amp * std::sin(phi);
        const double z_ax = zc + amp * std::cos(phi);
        const double r_hel = std::sqrt(std::pow(static_cast<double>(y) - y_ax, 2.0) + std::pow(static_cast<double>(z) - z_ax, 2.0));
        double r_eff = radius_lu;
        if (stenosis_frac > 0.01)
        {
          const double x_p = (static_cast<double>(x) - 0.50 * static_cast<double>(nx)) / (0.18 * static_cast<double>(nx));
          r_eff = radius_lu * (1.0 - 0.42 * stenosis_frac * std::exp(-x_p * x_p));
        }
        return (r_hel >= r_eff);
      }

      if (geo_mode == 13)
      {
        // Microvascular Capillary Flow-Divider Pillar: central cylindrical post splitting RBC stream into twin channels!
        if (d_cyl >= 0.0)
          return true;
        const double r_post = std::min(0.46, std::max(0.20, 0.58 * stenosis_frac)) * radius_lu;
        const double dx_p = static_cast<double>(x) - 0.50 * static_cast<double>(nx);
        const double d_post = std::sqrt(dx_p * dx_p + dy * dy);
        return (d_post <= r_post);
      }

      if (geo_mode == 14)
      {
        // Multi-Bead Fibromuscular Micro-Arteriole: 3 smooth periodic dilations & micro-throats along x!
        const double phi = 6.0 * 3.14159265358979323846 * static_cast<double>(x) / static_cast<double>(nx);
        const double amp = 0.34 * std::max(0.30, stenosis_frac);
        const double r_eff = radius_lu * (1.0 + amp * std::sin(phi));
        return (std::sqrt(dy * dy + dz * dz) >= r_eff);
      }

      if (geo_mode == 15)
      {
        // Staggered Twin DLD Microfluidic RBC-Sorting Pillars (deterministic lateral displacement!)
        if (d_cyl >= 0.0)
          return true;
        const double r_p = std::min(0.32, std::max(0.16, 0.42 * stenosis_frac)) * radius_lu;
        const double d1 = std::sqrt(std::pow(static_cast<double>(x) - 0.36 * static_cast<double>(nx), 2.0) + std::pow(dy - 0.30 * radius_lu, 2.0));
        const double d2 = std::sqrt(std::pow(static_cast<double>(x) - 0.64 * static_cast<double>(nx), 2.0) + std::pow(dy + 0.30 * radius_lu, 2.0));
        return (d1 <= r_p || d2 <= r_p);
      }

      if (geo_mode == 16)
      {
        // Twin-Sac Bilobed Microvascular Dumbbell Aneurysm (dual expansion vortices at 0.33*nx & 0.67*nx)
        const double amp = std::max(0.24, 0.72 * stenosis_frac);
        const double e1 = std::exp(-std::pow((static_cast<double>(x) - 0.33 * static_cast<double>(nx)) / (0.12 * static_cast<double>(nx)), 2.0));
        const double e2 = std::exp(-std::pow((static_cast<double>(x) - 0.67 * static_cast<double>(nx)) / (0.12 * static_cast<double>(nx)), 2.0));
        const double r_eff = radius_lu * (1.0 + amp * std::max(e1, 0.94 * e2));
        return (std::sqrt(dy * dy + dz * dz) >= r_eff);
      }

      // Outside cylindrical microvessel lumen -> solid BounceBack wall
      if (d_cyl >= 0.0)
        return true;

      // Optional asymmetric mural platelet-fibrin thrombus bulge protruding from bottom wall
      if (stenosis_frac > 0.01)
      {
        const double x_rel  = dx / (0.19 * static_cast<double>(nx));
        const double z_rel  = dz / (0.78 * radius_lu);
        const double bump_h = stenosis_frac * (2.0 * radius_lu);
        const double env    = std::exp(-x_rel * x_rel) * std::exp(-0.65 * z_rel * z_rel);
        const double y_wall = (yc - radius_lu) + bump_h * env;
        if (static_cast<double>(y) <= y_wall)
          return true;
      }

      return false;
    }

    MicroVesselThrombusDomain3D *clone() const override
    {
      return new MicroVesselThrombusDomain3D(*this);
    }

  private:
    plint  nx, ny, nz;
    double radius_lu, stenosis_frac, aneurysm_frac;
    double yc, zc, xc;
    int    geo_mode;
  };
} // namespace

int main(int argc, char *argv[])
{
  if (argc < 2)
  {
    std::cerr << "Usage: " << argv[0] << " <config.xml>" << std::endl;
    return -1;
  }

  HemoCell hemocell(argv[1], argc, argv);
  Config  *cfg = hemocell.cfg;
  param::lbm_base_parameters(*cfg);
  param::printParameters();

  const plint  nx            = (*cfg)["domain"]["nx"].read<int>();
  const plint  ny            = (*cfg)["domain"]["ny"].read<int>();
  const plint  nz            = (*cfg)["domain"]["nz"].read<int>();
  const double radius_lu     = (*cfg)["domain"]["radiusLU"].read<double>();
  const double stenosis_frac = (*cfg)["domain"]["stenosisFrac"].read<double>();
  const double aneurysm_frac = (*cfg)["domain"]["aneurysmFrac"].read<double>();
  const double yc_lu         = (*cfg)["domain"]["ycLU"].read<double>();
  const int    geo_mode      = (*cfg)["domain"]["geoMode"].read<int>();
  const double dp_dx_pam     = (*cfg)["domain"]["pressureGradPaM"].read<double>();
  const bool   use_plt       = ((*cfg)["domain"]["enablePLT"].read<int>() != 0);
  const unsigned env_width   = 2;

  // Create Palabos 3D D3Q19 fluid lattice with Guo external pressure-gradient forcing
  hemocell.lattice = new MultiBlockLattice3D<T, DESCRIPTOR>(
      defaultMultiBlockPolicy3D().getMultiBlockManagement(nx, ny, nz, env_width),
      defaultMultiBlockPolicy3D().getBlockCommunicator(),
      defaultMultiBlockPolicy3D().getCombinedStatistics(),
      defaultMultiBlockPolicy3D().getMultiCellAccess<T, DESCRIPTOR>(),
      new GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1.0 / param::tau));

  // Impose BounceBack solid walls (vessel + mural thrombus / aneurysm / stent struts / Venturi)
  defineDynamics(*hemocell.lattice,
                 hemocell.lattice->getBoundingBox(),
                 new MicroVesselThrombusDomain3D(nx, ny, nz, radius_lu, stenosis_frac, aneurysm_frac, yc_lu, geo_mode),
                 new plb::BounceBack<T, DESCRIPTOR>(1.0));

  hemocell.lattice->toggleInternalStatistics(false);
  hemocell.lattice->periodicity().toggleAll(false);
  hemocell.lattice->periodicity().toggle(0, true);
  hemocell.latticeEquilibrium(1.0, plb::Array<T, 3>(0.0, 0.0, 0.0));

  // Convert physical pressure gradient dP/dx [Pa/m] to LBM body force
  const double scaling = param::dx * param::dx * param::dt * param::dt / param::dm;
  const plb::Array<T, 3> driving_force(dp_dx_pam * scaling, 0.0, 0.0);

  setExternalVector(*hemocell.lattice,
                    hemocell.lattice->getBoundingBox(),
                    DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    driving_force);

  hemocell.lattice->initialize();
  hemocell.initializeCellfield();

  const int step_mat = (*cfg)["ibm"]["stepMaterialEvery"].read<int>();
  const int step_prt = (*cfg)["ibm"]["stepParticleEvery"].read<int>();

  // Register genuine Zavodszky et al. 2017 deformable biconcave RBCs
  hemocell.addCellType<RbcHighOrderModel>("RBC", RBC_FROM_SPHERE);
  hemocell.setMaterialTimeScaleSeparation("RBC", step_mat);
  hemocell.setInitialMinimumDistanceFromSolid("RBC", 0.35); // micrometers

  // Register oblate ellipsoidal Platelets (when enabled)
  if (use_plt)
  {
    hemocell.addCellType<PltSimpleModel>("PLT", ELLIPSOID_FROM_SPHERE);
    hemocell.setMaterialTimeScaleSeparation("PLT", step_mat);
    hemocell.setInitialMinimumDistanceFromSolid("PLT", 0.25);
  }

  hemocell.setParticleVelocityUpdateTimeScaleSeparation(step_prt);

  // Inter-cellular short-range repulsion to prevent membrane overlap at high Hct
  const double k_rep   = (*cfg)["domain"]["kRep"].read<double>();
  const double rep_cut = (*cfg)["domain"]["RepCutoff"].read<double>();
  hemocell.setRepulsion(k_rep, rep_cut);
  hemocell.setRepulsionTimeScaleSeperation(step_mat);

  // Configure HDF5 outputs
  hemocell.setFluidOutputs({OUTPUT_VELOCITY, OUTPUT_DENSITY});
  hemocell.setOutputs("RBC", {OUTPUT_POSITION, OUTPUT_TRIANGLES, OUTPUT_FORCE});
  if (use_plt)
    hemocell.setOutputs("PLT", {OUTPUT_POSITION, OUTPUT_TRIANGLES, OUTPUT_FORCE});

  // Periodic X-direction flow & cell wrap-around
  hemocell.setSystemPeriodicity(0, true);

  // Warm up cell-free Poiseuille/stenotic plasma flow first for smooth startup
  const unsigned warmup = (*cfg)["parameters"]["warmup"].read<unsigned>();
  for (unsigned i = 0; i < warmup; ++i)
  {
    hemocell.lattice->collideAndStream();
  }

  // Record reference cell-free plasma mean velocity for relative apparent viscosity (eta_rel = u_plasma / u_blood)
  const FluidStatistics f_ref = FluidInfo::calculateVelocityStatistics(&hemocell);
  const double u_ref_lbm = std::max(f_ref.avg, 1e-9);

  // Load packed 3D RBCs & Platelets and write frame 0
  hemocell.loadParticles();
  hemocell.writeOutput();

  const unsigned tmax  = (*cfg)["sim"]["tmax"].read<unsigned>();
  const unsigned tmeas = (*cfg)["sim"]["tmeas"].read<unsigned>();

  std::ofstream csv("stats.csv");
  csv << "iter,t_ms,u_max_mms,u_mean_mms,eta_rel,f_mean_pn,f_max_pn,n_rbc,n_plt\n";

  const double to_mms = (param::dx / param::dt) * 1000.0;
  const double to_pn  = param::df * 1.0e12;

  auto log_row = [&]()
  {
    const FluidStatistics    fi = FluidInfo::calculateVelocityStatistics(&hemocell);
    const ParticleStatistics pi = ParticleInfo::calculateForceStatistics(&hemocell);
    const double eta_rel = u_ref_lbm / std::max(fi.avg, 1e-10);
    const int n_rbc = CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, "RBC");
    const int n_plt = use_plt ? CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, "PLT") : 0;
    csv << hemocell.iter << ","
        << std::fixed << std::setprecision(4) << (hemocell.iter * param::dt * 1000.0) << ","
        << (fi.max * to_mms) << ","
        << (fi.avg * to_mms) << ","
        << eta_rel << ","
        << (pi.avg * to_pn) << ","
        << (pi.max * to_pn) << ","
        << n_rbc << ","
        << n_plt << "\n";
    csv.flush();
  };
  log_row();

  while (hemocell.iter < tmax)
  {
    hemocell.iterate();

    setExternalVector(*hemocell.lattice,
                      hemocell.lattice->getBoundingBox(),
                      DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                      driving_force);

    if (hemocell.iter % tmeas == 0)
    {
      log_row();
      hemocell.writeOutput();
    }
  }

  csv.close();
  std::cout << "[HemoCell 2.6] Complete: iter=" << hemocell.iter
            << " dx=" << param::dx << " dt=" << param::dt
            << " tau=" << param::tau << std::endl;
  return 0;
}

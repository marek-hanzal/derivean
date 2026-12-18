#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct MechanicalLithosphereYieldProfile {
    double depthAveragedYieldStressPascals = 1.0e5;
    double thrustYieldStressPascals = 1.0e5;
    double strikeSlipYieldStressPascals = 1.0e5;
    double normalYieldStressPascals = 1.0e5;
    double depthIntegratedYieldForceNewtonsPerMeter = 0.0;
    double brittleDuctileTransitionDepthMeters = 0.0;
    double surfaceFrictionCoefficient = 0.60;
};

// Integrates the exact Andersonian Mohr-Coulomb brittle vs isotropic ductile lithospheric strength envelope
// tau_II(z) = min(tau_MC,regime(C_0, mu, (1 - lambda) P(z)), 2 * eta(z) * eps_dot_ref) across the exact
// material-partitioned 2D mechanical lithosphere [0, H_crust] U [H_crust, z_keel] U [z_keel, H_lith] along the
// conductive geotherm [T_skin -> T_base] (Anderson 1905; Hubbert & Rubey 1959; Sibson 1974; Byerlee 1978; Brace &
// Kohlstedt 1980; Kohlstedt, Evans & Mackwell 1995; Townend 2006). Brittle friction asymmetry enters strictly in the
// brittle branch BEFORE min(brittle, ductile), preserving exact 1:1:1 isotropy in purely ductile columns and exact
// C^1 continuity across both Moho and dehydrated cratonic keel boundaries.
[[nodiscard]] MechanicalLithosphereYieldProfile evaluateMechanicalLithosphereYieldProfile(
    double lithosphereThicknessMeters, double crustalThicknessMeters, double crustalDensityKilogramsPerCubicMeter,
    double mantleDensityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared,
    double surfaceSkinTemperatureKelvin, double lithosphereBaseTemperatureKelvin, double porePressureRatio,
    const thermodynamics::MaterialEquationOfState* crustEquation,
    const thermodynamics::MaterialEquationOfState* basementEquation, double solidCoherence,
    double dehydratedKeelThicknessMeters = 0.0, double referenceStrainRatePerSecond = 1.0e-15) noexcept;

// Barycentrically interpolates continuous 3D mantle/lithosphere fields onto the L_surface 2D crustal tier.
void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, const CrustalSurfaceConfiguration& configuration,
                             ThinShellCellInputs& thinShellInputsOut, std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             std::vector<double>& thermalLithosphereThicknessesOut,
                             std::vector<double>* thermalNegativeBuoyancyMassOut = nullptr,
                             core::WorkQueue* workQueue = nullptr,
                             std::vector<double>* mantleDynamicTopographyMetersOut = nullptr,
                             std::vector<double>* thermalSubsidenceMetersPerThicknessMeterOut = nullptr,
                             std::vector<double>* upperMantleHorizontalDivergencesPerSecondOut = nullptr,
                             std::vector<double>* thermalNegativeBuoyancyPerThicknessMeterOut = nullptr,
                             std::vector<double>* localThermalKeelSurvivalOut = nullptr,
                             std::vector<double>* keelIsopycnicUpliftMetersPerKeelMeterOut = nullptr);

// Composes smoothed exact zero-mean dynamic topography [m] from mantle dynamic pressure topography, current thermal
// lithosphere thickness, and Jordan (1978) depleted harzburgite keel chemical buoyancy (Hager et al. 1985; Parsons &
// Sclater 1977; Stein & Stein 1992; Jordan 1978; Schutt & Lesher 2006).
void composeZeroMeanDynamicTopographyMeters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            std::span<const double> mantleDynamicTopographyMeters,
                                            std::span<const double> thermalSubsidenceMetersPerThicknessMeter,
                                            std::span<const float> thermalLithosphereThicknessMeters,
                                            std::uint32_t coarseToFineSmoothingPasses,
                                            std::vector<double>& dynamicTopographyMetersOut,
                                            core::WorkQueue* workQueue = nullptr,
                                            std::span<const double> keelIsopycnicUpliftMetersPerKeelMeter = {},
                                            std::span<const float> depletedMantleKeelThicknessMeters = {});

} // namespace derivean::simulation::crustalSurface

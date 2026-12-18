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

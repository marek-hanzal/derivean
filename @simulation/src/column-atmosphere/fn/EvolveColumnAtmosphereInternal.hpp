#pragma once

#include "column-atmosphere/schema/AtmosphereOutgassingStepResult.hpp"
#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::simulation::columnAtmosphere::detail {

[[nodiscard]] AtmosphereOutgassingStepResult applyAtmosphereMagmaOceanAndVolcanicOutgassing(
    planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
    const VolcanicAtmosphereForcing& volcanicForcing, double durationSeconds, double gravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin, bool applySecularWeatheringAndEscape,
    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue);

void exchangeMantleVolatileEnthalpy(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                    const ColumnAtmosphereStepSummary& summary,
                                    const AtmosphereOutgassingStepResult& outgassingResult,
                                    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
                                    core::WorkQueue* workQueue);

[[nodiscard]] double computeTargetVolatileWithPendingCarbonDioxideJoules(
    const PlanetAtmosphereState& atmosphere, double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
    double spatialWaterMassKilograms, double spatialIceMassKilograms, double pendingCarbonDioxideKilograms,
    double spatialVegetationCarbonMassKilograms = 0.0) noexcept;

[[nodiscard]] double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
    const planetColumns::PlanetColumns& columns, const PlanetAtmosphereState& atmosphere,
    const GlobalColumnSurfaceSummary& surface, double gravityMetersPerSecondSquared,
    double pendingAtmosphericCarbonDioxideKilograms = 0.0);

void runCoupledSurfacePhaseClosure(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                   ColumnAtmosphereStepSummary& summary, double gravityMetersPerSecondSquared,
                                   core::WorkQueue* workQueue, double pendingAtmosphericCarbonDioxideKilograms,
                                   int maximumIterations);

} // namespace derivean::simulation::columnAtmosphere::detail

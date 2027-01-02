#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/schema/AtmosphereOutgassingStepResult.hpp"
#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAtmosphere::detail {

[[nodiscard]] inline double computeSpeciesPartialPressurePascals(const PlanetAtmosphereState& atmosphere,
                                                                 double speciesMassKilograms,
                                                                 double speciesMolarMassKilogramsPerMole,
                                                                 double surfaceAreaSquareMeters,
                                                                 double gravityMetersPerSecondSquared) noexcept {
    if (!(speciesMassKilograms > 0.0) || !(speciesMolarMassKilogramsPerMole > 0.0) ||
        !(surfaceAreaSquareMeters > 0.0)) {
        return 0.0;
    }
    const double totalGasMass = atmosphere.totalAtmosphericGasMassKilograms();
    if (!(totalGasMass > 0.0)) {
        return 0.0;
    }
    const double totalMoles =
        (atmosphere.atmosphericWaterVaporMassKilograms / waterMolarMassKilogramsPerMole) +
        (atmosphere.atmosphericCarbonDioxideMassKilograms / carbonDioxideMolarMassKilogramsPerMole) +
        (atmosphere.atmosphericNitrogenMassKilograms / nitrogenMolarMassKilogramsPerMole) +
        (atmosphere.atmosphericOxygenMassKilograms / oxygenMolarMassKilogramsPerMole) +
        (atmosphere.atmosphericSilicateVaporMassKilograms / silicateVaporMolarMassKilogramsPerMole);
    if (!(totalMoles > 0.0)) {
        return 0.0;
    }
    const double totalPressurePascals = totalGasMass * (gravityMetersPerSecondSquared / surfaceAreaSquareMeters);
    const double moleFraction = (speciesMassKilograms / speciesMolarMassKilogramsPerMole) / totalMoles;
    return totalPressurePascals * moleFraction;
}

[[nodiscard]] AtmosphereOutgassingStepResult applyAtmosphereMagmaOceanAndVolcanicOutgassing(
    planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
    const VolcanicAtmosphereForcing& volcanicForcing, double durationSeconds, double gravityMetersPerSecondSquared,
    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin, bool applySecularWeatheringAndEscape,
    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue);

void applyLayeredThermalDecarbonationAndDehydration(planetColumns::PlanetColumns& columns,
                                                    GlobalColumnSurfaceSummary& workingSurface, double durationSeconds,
                                                    double gravityMetersPerSecondSquared,
                                                    AtmosphereOutgassingStepResult& outgassingResult,
                                                    ColumnAtmosphereStepSummary& summary, core::WorkQueue* workQueue);

void exchangeMantleVolatileEnthalpy(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                    const ColumnAtmosphereStepSummary& summary,
                                    const AtmosphereOutgassingStepResult& outgassingResult,
                                    double meanSurfaceTemperatureKelvin, double meanMantleTemperatureKelvin,
                                    core::WorkQueue* workQueue);

[[nodiscard]] double computeTargetVolatileWithPendingCarbonDioxideJoules(
    const PlanetAtmosphereState& atmosphere, double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
    double spatialWaterMassKilograms, double spatialIceMassKilograms, double pendingCarbonDioxideKilograms,
    double spatialVegetationCarbonMassKilograms = 0.0, double spatialCrustalPoreFluidMassKilograms = 0.0,
    double spatialEvaporiteMassKilograms = 0.0, double spatialPoreCarbonateSoluteMassKilograms = 0.0,
    double spatialPoreSilicaSoluteMassKilograms = 0.0, double spatialPoreHaliteSoluteMassKilograms = 0.0) noexcept;

struct AtmospherePhaseClosureWorkspace;

[[nodiscard]] AtmospherePhaseClosureWorkspace& acquireThreadLocalAtmospherePhaseClosureWorkspace() noexcept;

[[nodiscard]] double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(
    const planetColumns::PlanetColumns& columns, const PlanetAtmosphereState& atmosphere,
    const GlobalColumnSurfaceSummary& surface, double gravityMetersPerSecondSquared,
    double pendingAtmosphericCarbonDioxideKilograms = 0.0, AtmospherePhaseClosureWorkspace* workspace = nullptr,
    core::WorkQueue* workQueue = nullptr);

void runCoupledSurfacePhaseClosure(planetColumns::PlanetColumns& columns, GlobalColumnSurfaceSummary& workingSurface,
                                   ColumnAtmosphereStepSummary& summary, double gravityMetersPerSecondSquared,
                                   core::WorkQueue* workQueue, double pendingAtmosphericCarbonDioxideKilograms,
                                   int maximumIterations);

} // namespace derivean::simulation::columnAtmosphere::detail

#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {

std::expected<ColumnAtmosphereStepSummary, std::string> evolveColumnAtmosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    const VolcanicAtmosphereForcing& volcanicForcing, std::stop_token cancellation, core::WorkQueue* workQueue,
    bool applySecularWeatheringAndEscape) {
    ColumnAtmosphereStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column atmosphere evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column atmosphere evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column atmosphere evolution cancelled");
    }
    if (!columns.parameters.enableAtmosphere) {
        return summary;
    }

    auto& atmosphere = columns.atmosphere;
    GlobalColumnSurfaceSummary workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double meanSurfaceTemperatureKelvin = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);

    // 1, 2, 3a, 3b. Magma-ocean exsolution, volcanic outgassing, subduction recycling, and thermal decarbonation.
    const AtmosphereOutgassingStepResult outgassingResult = detail::applyAtmosphereMagmaOceanAndVolcanicOutgassing(
        columns, workingSurface, volcanicForcing, durationSeconds, gravityMetersPerSecondSquared,
        meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin, applySecularWeatheringAndEscape, summary);

    // 3c. Conservative mantle-volatile enthalpy exchange routed strictly to mantle columns.
    detail::exchangeMantleVolatileEnthalpy(columns, workingSurface, summary,
                                           outgassingResult.subductedMantleReturnCarbonDioxideKilograms,
                                           meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin, workQueue);

    // 4 & 5. Pre-escape coupled Dalton H2O/silicate phase equilibration so weathering and space escape act on exact
    //        self-consistent gas phases and buffered surface temperature.
    detail::runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravityMetersPerSecondSquared, workQueue,
                                          outgassingResult.stepCarbonDioxideSupplyKilograms, 4);

    // 6. Coupled carbonate-silicate weathering thermostat & 7. Secular atmospheric escape to space.
    // Neither weathering nor space escape mutates column arrays, so workingSurface remains valid directly into step 8.
    if (applySecularWeatheringAndEscape) {
        summary.weatheredCarbonDioxideMassKilograms = solveCoupledCarbonateSilicateWeathering(
            columns, workingSurface, interval, outgassingResult.stepCarbonDioxideSupplyKilograms);
        summary.spaceEscapedMassKilograms = applySecularAtmosphericEscape(columns, workingSurface, interval);
    }

    // 8. Final self-consistent coupled phase + enthalpy closure so committed gas partial pressures, surface
    //    temperature, and stored volatile internal energy match exact Clausius-Clapeyron coexistence without lag.
    detail::runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravityMetersPerSecondSquared, workQueue,
                                          0.0, 8);

    atmosphere.lastEquilibratedMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 1.0);
    refreshDerivedAtmosphereState(atmosphere, gravityMetersPerSecondSquared,
                                  workingSurface.totalSurfaceAreaSquareMeters,
                                  workingSurface.meanSurfaceTemperatureKelvin, workingSurface.meanBareBondAlbedo);
    return summary;
}

} // namespace derivean::simulation::columnAtmosphere

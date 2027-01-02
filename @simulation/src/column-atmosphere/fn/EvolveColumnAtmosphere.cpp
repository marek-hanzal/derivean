#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereWeathering.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"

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
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    auto& atmosphere = columns.atmosphere;
    GlobalColumnSurfaceSummary workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double meanSurfaceTemperatureKelvin = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);

    // 1, 2, 3a, 3b. Magma-ocean exsolution, volcanic outgassing, subduction recycling, and thermal decarbonation.
    const AtmosphereOutgassingStepResult outgassingResult = detail::applyAtmosphereMagmaOceanAndVolcanicOutgassing(
        columns, workingSurface, volcanicForcing, durationSeconds, gravityMetersPerSecondSquared,
        meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin, applySecularWeatheringAndEscape, summary, workQueue);

    // 3c. Conservative mantle-volatile enthalpy exchange routed strictly to mantle columns.
    detail::exchangeMantleVolatileEnthalpy(columns, workingSurface, summary, outgassingResult,
                                           meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin, workQueue);

    // 4-7. When secular weathering and escape are active, close coupled Dalton H2O/silicate vapor phases before
    //      weathering/escape so both act on self-consistent gas phases and buffered surface temperature. When secular
    //      weathering/escape are disabled (Strang phase sync), step 8 below performs the single full phase closure.
    if (applySecularWeatheringAndEscape) {
        detail::runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravityMetersPerSecondSquared,
                                              workQueue, outgassingResult.stepCarbonDioxideSupplyKilograms, 4);
        summary.weatheredCarbonDioxideMassKilograms = solveCoupledCarbonateSilicateWeathering(
            columns, workingSurface, interval, outgassingResult.stepCarbonDioxideSupplyKilograms);
        double postEscapeSpatialWaterMass = workingSurface.totalSpatialSurfaceWaterMassKilograms;
        double postEscapeSpatialIceMass = workingSurface.totalSpatialSurfaceIceMassKilograms;
        summary.spaceEscapedMassKilograms = applySecularAtmosphericEscape(
            columns, workingSurface, interval, workQueue, &postEscapeSpatialWaterMass, &postEscapeSpatialIceMass);
        if (summary.spaceEscapedMassKilograms > 0.0 && workingSurface.totalSpatialSurfaceWaterMassKilograms > 0.0) {
            workingSurface.totalSpatialSurfaceWaterMassKilograms = postEscapeSpatialWaterMass;
            workingSurface.totalSpatialSurfaceIceMassKilograms = postEscapeSpatialIceMass;
        }
    }

    // 7b. Keep per-column spatial crust carbonate CO2 synchronized to exact machine closure with atmosphere state,
    //     excluding subduction/thermal removals already performed directly on authoritative stratigraphic horizons.
    const double pendingSpatialSubductionCarbonate =
        std::max(0.0, summary.subductedCarbonateRecycledMassKilograms -
                          outgassingResult.alreadyAppliedSpatialSubductionCarbonateKilograms);
    const double pendingSpatialThermalCarbonate =
        std::max(0.0, summary.thermallyDecarbonatedMassKilograms -
                          outgassingResult.alreadyAppliedSpatialThermalDecarbonationKilograms);
    synchronizeSpatialCrustCarbonatePartition(columns, summary.weatheredCarbonDioxideMassKilograms,
                                              pendingSpatialSubductionCarbonate, pendingSpatialThermalCarbonate,
                                              workQueue, outgassingResult.metamorphicDecarbonatedMassKilograms);
    if (summary.weatheredCarbonDioxideMassKilograms > 0.0 || pendingSpatialSubductionCarbonate > 0.0 ||
        pendingSpatialThermalCarbonate > 0.0 || outgassingResult.metamorphicDecarbonatedMassKilograms > 0.0) {
        workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
    }

    // 8. Final self-consistent coupled phase + enthalpy closure so committed gas partial pressures, surface
    //    temperature, and stored volatile internal energy match exact Clausius-Clapeyron coexistence without lag.
    detail::runCoupledSurfacePhaseClosure(columns, workingSurface, summary, gravityMetersPerSecondSquared, workQueue,
                                          0.0, 8);

    atmosphere.lastEquilibratedMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 1.0);
    refreshDerivedAtmosphereState(atmosphere, gravityMetersPerSecondSquared,
                                  workingSurface.totalSurfaceAreaSquareMeters,
                                  workingSurface.meanSurfaceTemperatureKelvin, workingSurface.meanBareBondAlbedo,
                                  workingSurface.totalSpatialSurfaceWaterMassKilograms);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

double closeSurfaceWaterVaporEquilibrium(planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U || !columns.parameters.enableAtmosphere) {
        return 0.0;
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);
    GlobalColumnSurfaceSummary workingSurface = summarizeGlobalSurfaceColumns(columns, workQueue);
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    ColumnAtmosphereStepSummary phaseSummary{};
    detail::runCoupledSurfacePhaseClosure(columns, workingSurface, phaseSummary, gravityMetersPerSecondSquared,
                                          workQueue, 0.0, 8);
    refreshDerivedAtmosphereState(columns.atmosphere, gravityMetersPerSecondSquared,
                                  workingSurface.totalSurfaceAreaSquareMeters,
                                  workingSurface.meanSurfaceTemperatureKelvin, workingSurface.meanBareBondAlbedo,
                                  workingSurface.totalSpatialSurfaceWaterMassKilograms);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return std::max(0.0, -phaseSummary.condensedWaterMassChangeKilograms);
}

} // namespace derivean::simulation::columnAtmosphere

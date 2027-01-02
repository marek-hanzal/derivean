#include "column-biosphere/fn/EvolveColumnBiosphere.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-biosphere/fn/EvolveColumnTerrestrialBiosphere.hpp"
#include "column-biosphere/fn/IntegrateBiosphereRedox.hpp"
#include "column-biosphere/fn/InternalTerrestrialBiosphereHelpers.hpp"
#include "column-biosphere/fn/SampleBiosphereHabitability.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnBiosphere {

std::expected<ColumnBiosphereStepSummary, std::string> evolveColumnBiosphere(planetColumns::PlanetColumns& columns,
                                                                             const time::PhysicalInterval& interval,
                                                                             const BiosphereStepForcing& forcing,
                                                                             std::stop_token cancellation,
                                                                             core::WorkQueue* workQueue) {
    ColumnBiosphereStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column biosphere evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column biosphere evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column biosphere evolution cancelled");
    }
    if (!columns.parameters.enableBiosphere || !columns.parameters.enableAtmosphere) {
        return summary;
    }

    auto& atmosphere = columns.atmosphere;
    const BiosphereHabitabilitySummary habitability = sampleBiosphereHabitability(columns, workQueue);
    summary.habitableSunlitOceanFraction = habitability.habitableSunlitOceanFraction;
    summary.subaerialLandFraction = habitability.subaerialLandFraction;

    columnAtmosphere::GlobalColumnSurfaceSummary workingSurface =
        columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
    const bool hasAnyWater = workingSurface.totalSpatialSurfaceWaterMassKilograms > 0.0 ||
                             atmosphere.condensedSurfaceWaterMassKilograms > 0.0 ||
                             atmosphere.atmosphericWaterVaporMassKilograms > 0.0;
    bool hasAnySoil = false;
    for (const double soilMass : columns.soilRegolithMassKilograms) {
        if (soilMass > 0.0) {
            hasAnySoil = true;
            break;
        }
    }
    if (!(habitability.habitableSunlitOceanFraction > 0.0) && !(atmosphere.atmosphericOxygenMassKilograms > 0.0) &&
        !(atmosphere.buriedOrganicCarbonMassKilograms > 0.0) &&
        !(atmosphere.crustalOxidizedOxygenMassKilograms > 0.0) &&
        !(workingSurface.totalSpatialVegetationCarbonMassKilograms > 0.0) && !hasAnySoil && !hasAnyWater &&
        !(forcing.climateContext != nullptr && forcing.climateContext->valid)) {
        return summary;
    }
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    const double durationYears = durationSeconds / chronology::secondsPerJulianYear;
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double surfaceAreaSquareMeters = std::max(workingSurface.totalSurfaceAreaSquareMeters, 1.0);
    const double areaScale = surfaceAreaSquareMeters / atmosphereState::earthReferenceSurfaceAreaSquareMeters;
    const double meanSurfaceTemperatureKelvin = std::max(workingSurface.meanSurfaceTemperatureKelvin, 10.0);
    const double meanMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 10.0);

    const double beforeSurfaceVolatileEnergyJoules = columnAtmosphere::computeSurfaceVolatileTargetEnergyJoules(
        atmosphere, meanSurfaceTemperatureKelvin, workingSurface.totalSpatialSurfaceWaterMassKilograms,
        workingSurface.totalSpatialSurfaceIceMassKilograms, workingSurface.totalSpatialVegetationCarbonMassKilograms);
    const double beforeMantleVolatileEnergyJoules =
        columnAtmosphere::computeMantleVolatileTargetEnergyJoules(atmosphere, meanMantleTemperatureKelvin);

    columnHydrosphere::HydrosphereErosionClimateContext fallbackClimate{};
    const columnHydrosphere::HydrosphereErosionClimateContext* activeClimate = forcing.climateContext;
    if ((activeClimate == nullptr || !activeClimate->valid) && hasAnyWater) {
        fallbackClimate = detail::buildFallbackBiosphereClimateContext(
            columns, interval.beginSeconds.toDouble() + 0.5 * durationSeconds, workQueue);
        if (fallbackClimate.valid) {
            activeClimate = &fallbackClimate;
        }
    }
    const detail::TerrestrialBurialCapacitySample terrestrialBurialCapacity =
        detail::sampleTerrestrialOrganicBurialCapacity(columns, activeClimate, workQueue);

    const double totalWeatheringRateKilogramsPerYear =
        std::max(0.0, forcing.weatheredCarbonDioxideMassKilograms) / durationYears;
    const double continentalPhosphorusYield =
        seafloorWeatheringPhosphorusBaseYield +
        (1.0 - seafloorWeatheringPhosphorusBaseYield) *
            std::clamp(workingSurface.continentalAreaFraction / oxidativeWeatheringReferenceLandFraction, 0.0, 1.5);
    const double normalizedWeatheringRate =
        (totalWeatheringRateKilogramsPerYear * continentalPhosphorusYield) /
        std::max(referenceContinentalWeatheringRateKilogramsPerYear * areaScale, 1.0);
    const double nutrientSupplyFactor =
        std::clamp(std::pow(std::max(normalizedWeatheringRate, 0.0), weatheringNutrientSupplyExponent),
                   minimumMarinePhosphorusNutrientFactor, maximumWeatheringNutrientFactor);
    const double volcanicMagmaRateKilogramsPerYear = std::max(0.0, forcing.volcanicMagmaMassKilograms) / durationYears;
    const double basalHeatFluxRatio = std::max(0.0, workingSurface.meanBasalHeatFluxWattsPerSquareMeter) /
                                      referenceModernBasalHeatFluxWattsPerSquareMeter;
    const double hydrothermalOxygenSinkRateKilogramsPerYear =
        referenceHydrothermalOxygenSinkRateKilogramsPerYear * areaScale * habitability.oceanAreaFraction *
        std::min(std::pow(basalHeatFluxRatio, hydrothermalHeatFluxPowerExponent), maximumHydrothermalHeatFluxScale);
    const double subductedBasaltRatio =
        (workingSurface.totalBasaltMassKilograms > 0.0 && forcing.subductedBasaltRecycledKilograms > 0.0)
            ? (forcing.subductedBasaltRecycledKilograms / workingSurface.totalBasaltMassKilograms)
            : 0.0;
    const double oceanicRedoxShare =
        std::max(0.05, 1.0 - workingSurface.continentalAreaFraction) * oceanicSubductableRedoxFraction;

    const double divertedWeatheredCarbonateTotal = detail::integrateGlobalBiosphereRedox(
        atmosphere,
        detail::BiosphereRedoxIntegrationInputs{
            .durationYears = durationYears,
            .areaScale = areaScale,
            .pressurePerKilogram = gravityMetersPerSecondSquared / surfaceAreaSquareMeters,
            .habitableSunlitOceanFraction = habitability.habitableSunlitOceanFraction,
            .subaerialLandFraction = habitability.subaerialLandFraction,
            .nutrientSupplyFactor = nutrientSupplyFactor,
            .volcanicOxygenDemandRateKilogramsPerYear =
                volcanicMagmaRateKilogramsPerYear * volcanicOxygenDemandPerKilogramMagma +
                hydrothermalOxygenSinkRateKilogramsPerYear,
            .totalSubductionDecayRate = subductedBasaltRatio * oceanicRedoxShare,
            .stepWeatheredCarbonDioxideMassKilograms = std::max(0.0, forcing.weatheredCarbonDioxideMassKilograms),
            .terrestrialBurialBaseRateCarbonKilogramsPerYear =
                terrestrialBurialCapacity.baseBurialRateCarbonKilogramsPerYear,
            .terrestrialBurialMeanAridityIndex = terrestrialBurialCapacity.weightedMeanAridityIndex,
        },
        summary);

    if (divertedWeatheredCarbonateTotal > 0.0) {
        columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, 0.0, 0.0, 0.0, workQueue,
                                                                    divertedWeatheredCarbonateTotal);
    }

    // Refresh hydrostatic partial pressures and Chapman O3 so terrestrial flora sees post-redox UV shielding & O2.
    columnAtmosphere::refreshHydrostaticAtmosphereState(atmosphere, gravityMetersPerSecondSquared,
                                                        surfaceAreaSquareMeters, meanSurfaceTemperatureKelvin);
    const detail::TerrestrialEvolutionOutput terrestrial =
        detail::evolveColumnTerrestrialSoilAndFlora(columns, activeClimate, durationYears, workQueue);
    summary.meanLandSoilThicknessMeters = terrestrial.meanLandSoilThicknessMeters;
    summary.meanLandBiomassCarbonDensityKilogramsPerSquareMeter =
        terrestrial.meanLandBiomassCarbonDensityKilogramsPerSquareMeter;
    summary.vegetatedLandFraction = terrestrial.vegetatedLandFraction;

    // Close sensible enthalpy strictly conservatively against crust and mantle columns (< 1e-15 energy residual).
    const double afterSurfaceVolatileEnergyJoules = columnAtmosphere::computeSurfaceVolatileTargetEnergyJoules(
        atmosphere, meanSurfaceTemperatureKelvin, workingSurface.totalSpatialSurfaceWaterMassKilograms,
        workingSurface.totalSpatialSurfaceIceMassKilograms, terrestrial.finalSpatialVegetationCarbonMassKilograms);
    const double afterMantleVolatileEnergyJoules =
        columnAtmosphere::computeMantleVolatileTargetEnergyJoules(atmosphere, meanMantleTemperatureKelvin);

    const double rawEnergyIntoCrustJoules = beforeSurfaceVolatileEnergyJoules - afterSurfaceVolatileEnergyJoules;
    const double desiredEnergyIntoCrustJoules =
        rawEnergyIntoCrustJoules > 0.0
            ? std::min(rawEnergyIntoCrustJoules, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoCrustJoules;
    double appliedEnergyIntoCrust = 0.0;
    if (std::abs(desiredEnergyIntoCrustJoules) > 1.0) {
        appliedEnergyIntoCrust =
            columnAtmosphere::transferGlobalCrustThermalEnergy(columns, desiredEnergyIntoCrustJoules, workQueue);
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergyIntoCrust;
    }

    const double rawEnergyIntoMantleJoules = beforeMantleVolatileEnergyJoules - afterMantleVolatileEnergyJoules;
    const double desiredEnergyIntoMantleJoules =
        rawEnergyIntoMantleJoules > 0.0
            ? std::min(rawEnergyIntoMantleJoules,
                       atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12))
            : rawEnergyIntoMantleJoules;
    double appliedEnergyIntoMantle = 0.0;
    if (std::abs(desiredEnergyIntoMantleJoules) > 1.0) {
        appliedEnergyIntoMantle = columnAtmosphere::transferGlobalMantleThermalEnergy(
            columns, desiredEnergyIntoMantleJoules, workingSurface.totalSolidAngle,
            workingSurface.totalMantleEnergyJoules, workQueue);
        atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergyIntoMantle;
    }

    if (std::abs(appliedEnergyIntoCrust) > 0.0 || std::abs(appliedEnergyIntoMantle) > 0.0 ||
        terrestrial.finalSpatialVegetationCarbonMassKilograms > 0.0 ||
        workingSurface.totalSpatialVegetationCarbonMassKilograms > 0.0) {
        workingSurface = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
    }
    atmosphere.lastEquilibratedMantleTemperatureKelvin = std::max(workingSurface.meanMantleTemperatureKelvin, 1.0);
    columnAtmosphere::refreshDerivedAtmosphereState(
        atmosphere, gravityMetersPerSecondSquared, surfaceAreaSquareMeters, workingSurface.meanSurfaceTemperatureKelvin,
        workingSurface.meanBareBondAlbedo, workingSurface.totalSpatialSurfaceWaterMassKilograms);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnBiosphere

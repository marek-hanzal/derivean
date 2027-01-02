#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <expected>
#include <string>

namespace derivean::engine::planetPersistence::detail {

template <typename VectorVisitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetColumnArrays(auto& columns, VectorVisitor&& visitVector) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... vectors) {
        (void)((outcome = visitVector(vectors), outcome.has_value()) && ...);
    };
    apply(columns.mantleMassKilograms, columns.mantleTemperatureKelvin, columns.mantleInternalEnergyJoules,
          columns.surfaceTemperatureKelvin, columns.surfaceHeatFluxWattsPerSquareMeter,
          columns.basalHeatFluxWattsPerSquareMeter, columns.lithosphereThicknessMeters, columns.surfaceLiquidFraction,
          columns.basaltMassKilograms, columns.felsicMassKilograms, columns.surfaceIronMassKilograms,
          columns.crustalPoreFluidMassKilograms, columns.cratonicKeelThicknessMeters, columns.crustTemperatureKelvin,
          columns.crustInternalEnergyJoules, columns.crustAgeSeconds,
          columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter, columns.waterMassKilograms,
          columns.surfaceIceMassKilograms, columns.surfaceIceFraction, columns.coarseSiliciclasticMassKilograms,
          columns.fineSiliciclasticMassKilograms, columns.crustCarbonateCarbonDioxideMassKilograms,
          columns.evaporiteThicknessMeters, columns.sedimentLithificationFraction,
          columns.maficVolcanicEdificeThicknessMeters, columns.felsicVolcanicEdificeThicknessMeters,
          columns.glacialErosionDepthMeters, columns.soilRegolithMassKilograms, columns.vegetationCarbonMassKilograms,
          columns.biogenicCarbonateCarbonDioxideMassKilograms, columns.basaltThicknessMeters,
          columns.felsicThicknessMeters, columns.crustalTotalThicknessMeters,
          columns.crustalTotalMassPerAreaKilogramsPerSquareMeter, columns.crustalAiryElevationMeters,
          columns.crustalHydrostaticMomentKilogramsPerMeter, columns.crustalThermalResistanceSquareMeterKelvinPerWatt,
          columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt, columns.flexuralDeflectionMeters,
          columns.elevationMeters, columns.mantleBuoyancyPotentialKelvin, columns.mantleVelocityEastMetersPerSecond,
          columns.mantleVelocityNorthMetersPerSecond, columns.climatePotentialTemperatureWarmStartKelvin,
          columns.oceanStreamfunctionWarmStartCubicMetersPerSecond,
          columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter, columns.plateVelocityEastMetersPerSecond,
          columns.plateVelocityNorthMetersPerSecond, columns.strainRatePerSecond, columns.brittleDamage,
          columns.lithosphereFabric, columns.slabPullLoadKilogramsPerSquareMeter, columns.slabPullForceNewtonsPerMeter,
          columns.slabPullDirectionEast, columns.slabPullDirectionNorth);
    return outcome;
}

template <typename VectorVisitor>
[[nodiscard]] std::expected<void, std::string> visitStratigraphicHorizonLayerArrays(auto& layer,
                                                                                    VectorVisitor&& visitVector) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... vectors) {
        (void)((outcome = visitVector(vectors), outcome.has_value()) && ...);
    };
    apply(layer.maficSilicateMassPerAreaKilogramsPerSquareMeter, layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter,
          layer.coarseClasticMassPerAreaKilogramsPerSquareMeter, layer.fineClasticMassPerAreaKilogramsPerSquareMeter,
          layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter,
          layer.evaporiteMassPerAreaKilogramsPerSquareMeter, layer.surfaceIronMassPerAreaKilogramsPerSquareMeter,
          layer.poreFluidMassPerAreaKilogramsPerSquareMeter,
          layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
          layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
          layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter, layer.porosityFraction,
          layer.cementationFraction, layer.brittleDamageFraction, layer.fabricCoherenceFraction,
          layer.fabricStrikeRadians, layer.depositionLocalizationFraction, layer.transportSourceAzimuthRadians,
          layer.basalUnconformitySharpness, layer.depositionTimeGigayears, layer.causalHistoryEventIdentifier);
    return outcome;
}

template <typename VectorVisitor>
[[nodiscard]] std::expected<void, std::string> visitExposedSurfaceAndTotalsArrays(auto& stratigraphy,
                                                                                  VectorVisitor&& visitVector) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... vectors) {
        (void)((outcome = visitVector(vectors), outcome.has_value()) && ...);
    };
    apply(stratigraphy.exposedSurface.exposedThicknessMeters,
          stratigraphy.exposedSurface.exposedCrystallineMaficFraction,
          stratigraphy.exposedSurface.exposedCrystallineFelsicFraction,
          stratigraphy.exposedSurface.exposedCoarseClasticFraction,
          stratigraphy.exposedSurface.exposedFineClasticFraction, stratigraphy.exposedSurface.exposedCarbonateFraction,
          stratigraphy.exposedSurface.exposedEvaporiteFraction, stratigraphy.exposedSurface.exposedCementationFraction,
          stratigraphy.evaporiteAndSoluteTotals.evaporiteMassPerAreaKilogramsPerSquareMeter,
          stratigraphy.evaporiteAndSoluteTotals.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter,
          stratigraphy.evaporiteAndSoluteTotals.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter,
          stratigraphy.evaporiteAndSoluteTotals.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    return outcome;
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitPlanetColumnsCumulativeLedgers(auto& columns,
                                                                                   ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(columns.elapsedSeconds, columns.mantleMechanicalDissipationRemainderJoules,
          columns.cumulativeRadiatedEnergyJoules, columns.cumulativeRadiatedEnergyCompensationJoules,
          columns.cumulativeSolarInputEnergyJoules, columns.cumulativeSolarInputEnergyCompensationJoules,
          columns.cumulativeRadiogenicHeatJoules, columns.cumulativeRadiogenicHeatCompensationJoules,
          columns.cumulativeMechanicalToInternalWorkJoules,
          columns.cumulativeMechanicalToInternalWorkCompensationJoules,
          columns.cumulativeViscousMechanicalDissipationJoules,
          columns.cumulativeViscousMechanicalDissipationCompensationJoules,
          columns.cumulativeBuoyancyMechanicalWorkJoules, columns.cumulativeBuoyancyMechanicalWorkCompensationJoules,
          columns.cumulativeSegregatedCoreIronMassKilograms,
          columns.cumulativeSegregatedCoreIronMassCompensationKilograms);
    return outcome;
}

template <typename ScalarVisitor>
[[nodiscard]] std::expected<void, std::string> visitImpactCraterRecordFields(auto& record,
                                                                             ScalarVisitor&& visitScalar) {
    std::expected<void, std::string> outcome{};
    auto apply = [&](auto&... fields) {
        (void)((outcome = visitScalar(fields), outcome.has_value()) && ...);
    };
    apply(record.centerDirectionX, record.centerDirectionY, record.centerDirectionZ, record.rimRadiusMeters,
          record.excavationDepthMeters, record.rimHeightMeters, record.centralUpliftHeightMeters,
          record.burialFillMeters, record.degradationFraction, record.complexityBlend, record.impactAngleRadians,
          record.impactAzimuthRadians, record.hostCellIndex, record.morphologySeed, record.historyEventIdentifier,
          record.causeEventIdentifier);
    return outcome;
}

} // namespace derivean::engine::planetPersistence::detail

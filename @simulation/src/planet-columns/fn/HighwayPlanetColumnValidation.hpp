// L1/prefetcher-bounded Google Highway SIMD validator for contiguous PlanetColumns chunk slices (378 lines; see
// Google Highway). Scans 1D arrays sequentially and coupled constraints in <= 7-stream passes to eliminate L1D/TLB
// thrashing; any failure falls back to exact scalar isValidColumnAtIndex to pinpoint firstFailedColumn bit-identically.
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/HighwayCrustPhaseProperties.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::planetColumns::detail {

template <typename PredicateType>
[[nodiscard]] inline bool validateDoubleRangeWithPredicateHighway(const std::vector<double>& values,
                                                                  std::size_t beginIndex, std::size_t vectorEnd,
                                                                  PredicateType&& predicate) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const double* data = values.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto vector = highway::LoadU(doubleTag, data + index);
        if (!highway::AllTrue(doubleTag, highway::And(highway::IsFinite(vector), predicate(doubleTag, vector)))) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool validateFiniteDoubleRangeHighway(const std::vector<double>& values, std::size_t beginIndex,
                                                           std::size_t vectorEnd) noexcept {
    return validateDoubleRangeWithPredicateHighway(values, beginIndex, vectorEnd, [](auto, auto vector) noexcept {
        return hwy::HWY_NAMESPACE::IsFinite(vector);
    });
}

[[nodiscard]] inline bool validateFiniteNonNegativeDoubleRangeHighway(const std::vector<double>& values,
                                                                      std::size_t beginIndex,
                                                                      std::size_t vectorEnd) noexcept {
    return validateDoubleRangeWithPredicateHighway(
        values, beginIndex, vectorEnd, [](auto doubleTag, auto vector) noexcept {
            return hwy::HWY_NAMESPACE::Ge(vector, hwy::HWY_NAMESPACE::Zero(doubleTag));
        });
}

[[nodiscard]] inline bool validateFinitePositiveDoubleRangeHighway(const std::vector<double>& values,
                                                                   std::size_t beginIndex,
                                                                   std::size_t vectorEnd) noexcept {
    return validateDoubleRangeWithPredicateHighway(
        values, beginIndex, vectorEnd, [](auto doubleTag, auto vector) noexcept {
            return hwy::HWY_NAMESPACE::Gt(vector, hwy::HWY_NAMESPACE::Zero(doubleTag));
        });
}

[[nodiscard]] inline bool validateFiniteBoundedDoubleRangeHighway(const std::vector<double>& values,
                                                                  std::size_t beginIndex, std::size_t vectorEnd,
                                                                  double lowerBound, double upperBound) noexcept {
    return validateDoubleRangeWithPredicateHighway(
        values, beginIndex, vectorEnd, [lowerBound, upperBound](auto doubleTag, auto vector) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            return highway::And(highway::Ge(vector, highway::Set(doubleTag, lowerBound)),
                                highway::Le(vector, highway::Set(doubleTag, upperBound)));
        });
}

[[nodiscard]] inline bool validateCoupledMassWaterAndFloatRangesHighway(const PlanetColumns& columns,
                                                                        std::size_t beginIndex,
                                                                        std::size_t vectorEnd) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const highway::Rebind<float, highway::ScalableTag<double>> floatTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    const auto partitionTolerance = highway::Set(doubleTag, 1.0e-9);

    const double* basaltData = columns.basaltMassKilograms.data();
    const double* felsicData = columns.felsicMassKilograms.data();
    const double* coarseData = columns.coarseSiliciclasticMassKilograms.data();
    const double* fineData = columns.fineSiliciclasticMassKilograms.data();
    const double* soilData = columns.soilRegolithMassKilograms.data();
    const double* carbonateData = columns.crustCarbonateCarbonDioxideMassKilograms.data();
    const double* biogenicData = columns.biogenicCarbonateCarbonDioxideMassKilograms.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto basalt = highway::LoadU(doubleTag, basaltData + index);
        const auto felsic = highway::LoadU(doubleTag, felsicData + index);
        const auto coarse = highway::LoadU(doubleTag, coarseData + index);
        const auto fine = highway::LoadU(doubleTag, fineData + index);
        const auto soil = highway::LoadU(doubleTag, soilData + index);
        const auto carbonate = highway::LoadU(doubleTag, carbonateData + index);
        const auto biogenic = highway::LoadU(doubleTag, biogenicData + index);
        const auto silicate = highway::Add(basalt, felsic);
        const auto siliciclasticLimit = highway::MulAdd(partitionTolerance, highway::Max(silicate, one), silicate);
        const auto biogenicLimit = highway::MulAdd(partitionTolerance, highway::Max(carbonate, one), carbonate);
        auto valid = highway::And(highway::IsFinite(basalt), highway::Ge(basalt, zero));
        valid = highway::And(valid, highway::And(highway::IsFinite(felsic), highway::Ge(felsic, zero)));
        valid = highway::And(valid, highway::And(highway::IsFinite(coarse), highway::Ge(coarse, zero)));
        valid = highway::And(valid, highway::And(highway::IsFinite(fine), highway::Ge(fine, zero)));
        valid = highway::And(valid, highway::And(highway::IsFinite(soil), highway::Ge(soil, zero)));
        valid = highway::And(valid, highway::Le(highway::Add(highway::Add(coarse, fine), soil), siliciclasticLimit));
        valid = highway::And(valid, highway::And(highway::IsFinite(carbonate), highway::Ge(carbonate, zero)));
        valid = highway::And(
            valid, highway::And(highway::IsFinite(biogenic),
                                highway::And(highway::Ge(biogenic, zero), highway::Le(biogenic, biogenicLimit))));
        if (!highway::AllTrue(doubleTag, valid)) {
            return false;
        }
    }

    const double* waterData = columns.waterMassKilograms.data();
    const double* iceMassData = columns.surfaceIceMassKilograms.data();
    const double* iceFractionData = columns.surfaceIceFraction.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto water = highway::LoadU(doubleTag, waterData + index);
        const auto iceMass = highway::LoadU(doubleTag, iceMassData + index);
        const auto iceFraction = highway::LoadU(doubleTag, iceFractionData + index);
        const auto icePresenceMatches = highway::Eq(highway::IfThenElseZero(highway::Gt(iceMass, zero), one),
                                                    highway::IfThenElseZero(highway::Gt(iceFraction, zero), one));
        const auto waterIceValid = highway::Or(highway::Eq(water, zero), highway::Le(iceMass, water));
        auto valid = highway::And(highway::IsFinite(water), highway::Ge(water, zero));
        valid = highway::And(valid, highway::And(highway::IsFinite(iceMass), highway::Ge(iceMass, zero)));
        valid = highway::And(valid, waterIceValid);
        valid = highway::And(valid,
                             highway::And(highway::IsFinite(iceFraction),
                                          highway::And(highway::Ge(iceFraction, zero), highway::Le(iceFraction, one))));
        valid = highway::And(valid, icePresenceMatches);
        if (!highway::AllTrue(doubleTag, valid)) {
            return false;
        }
    }

    const auto& catalog = columns.impactCraters;
    const auto originLower = highway::Set(doubleTag, 0.98);
    const auto originUpper = highway::Set(doubleTag, 1.02);
    const float* originXData = catalog.cellMaterialOriginX.data();
    const float* originYData = catalog.cellMaterialOriginY.data();
    const float* originZData = catalog.cellMaterialOriginZ.data();
    const float* climateWarmData = columns.climatePotentialTemperatureWarmStartKelvin.data();
    const float* oceanWarmData = columns.oceanStreamfunctionWarmStartCubicMetersPerSecond.data();
    const float* moistureWarmData = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data();
    const float* fluenceData = catalog.cellImpactFluencePerSquareKilometer.data();
    const float* burialData = catalog.cellImpactBurialDepthMeters.data();
    const float* degradationData = catalog.cellImpactDegradation.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto originX = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, originXData + index));
        const auto originY = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, originYData + index));
        const auto originZ = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, originZData + index));
        const auto lengthSquared =
            highway::MulAdd(originZ, originZ, highway::MulAdd(originY, originY, highway::Mul(originX, originX)));
        const auto climateWarm = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, climateWarmData + index));
        const auto oceanWarm = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, oceanWarmData + index));
        const auto moistureWarm = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, moistureWarmData + index));
        const auto fluence = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, fluenceData + index));
        const auto burial = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, burialData + index));
        const auto degradation = highway::PromoteTo(doubleTag, highway::LoadU(floatTag, degradationData + index));
        auto valid = highway::And(highway::IsFinite(originX),
                                  highway::And(highway::IsFinite(originY), highway::IsFinite(originZ)));
        valid = highway::And(
            valid, highway::And(highway::Ge(lengthSquared, originLower), highway::Le(lengthSquared, originUpper)));
        valid = highway::And(valid, highway::And(highway::IsFinite(climateWarm), highway::Ge(climateWarm, zero)));
        valid = highway::And(valid, highway::IsFinite(oceanWarm));
        valid = highway::And(valid, highway::And(highway::IsFinite(moistureWarm), highway::Ge(moistureWarm, zero)));
        valid = highway::And(valid, highway::And(highway::IsFinite(fluence), highway::Ge(fluence, zero)));
        valid = highway::And(valid, highway::And(highway::IsFinite(burial), highway::Ge(burial, zero)));
        valid = highway::And(valid,
                             highway::And(highway::IsFinite(degradation),
                                          highway::And(highway::Ge(degradation, zero), highway::Le(degradation, one))));
        if (!highway::AllTrue(doubleTag, valid)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool validateEnthalpyConsistencyRangeHighway(const PlanetColumns& columns, std::size_t beginIndex,
                                                                  std::size_t vectorEnd) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = highway::Zero(doubleTag);
    const auto one = highway::Set(doubleTag, 1.0);
    constexpr double relativeTolerance = 1.0e-4;
    constexpr double absoluteTolerance = 1.0e-6;
    constexpr double liquidTolerance = 1.0e-4;
    const auto relativeToleranceVector = highway::Set(doubleTag, relativeTolerance);
    const auto absoluteToleranceVector = highway::Set(doubleTag, absoluteTolerance);
    const auto liquidToleranceVector = highway::Set(doubleTag, liquidTolerance);

    const auto& mantleProperties = upperMantlePhaseProperties();
    const auto mantleSolidusEnthalpy = highway::Set(doubleTag, mantleProperties.specificHeatJoulesPerKilogramKelvin *
                                                                   mantleProperties.solidusTemperatureKelvin);
    const auto inverseMantleSpecificHeat =
        highway::Set(doubleTag, 1.0 / mantleProperties.specificHeatJoulesPerKilogramKelvin);
    const double* mantleEnergyData = columns.mantleInternalEnergyJoules.data();
    const double* mantleMassData = columns.mantleMassKilograms.data();
    const double* mantleTemperatureData = columns.mantleTemperatureKelvin.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto specificEnthalpy = highway::Div(highway::LoadU(doubleTag, mantleEnergyData + index),
                                                   highway::LoadU(doubleTag, mantleMassData + index));
        const auto solidState =
            highway::And(highway::Gt(specificEnthalpy, zero), highway::Le(specificEnthalpy, mantleSolidusEnthalpy));
        if (highway::AllTrue(doubleTag, solidState)) {
            const auto expectedTemperature = highway::Mul(specificEnthalpy, inverseMantleSpecificHeat);
            const auto error = highway::Abs(
                highway::Sub(highway::LoadU(doubleTag, mantleTemperatureData + index), expectedTemperature));
            const auto tolerance = highway::MulAdd(relativeToleranceVector, highway::Max(expectedTemperature, one),
                                                   absoluteToleranceVector);
            if (!highway::AllTrue(doubleTag, highway::Le(error, tolerance))) {
                return false;
            }
        } else {
            for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                const std::size_t column = index + lane;
                const auto expected = invertMantleSpecificEnthalpy(mantleEnergyData[column] / mantleMassData[column]);
                if (std::abs(mantleTemperatureData[column] - expected.temperatureKelvin) >
                    relativeTolerance * std::max(expected.temperatureKelvin, 1.0) + absoluteTolerance) {
                    return false;
                }
            }
        }
    }

    const double* basaltData = columns.basaltMassKilograms.data();
    const double* felsicData = columns.felsicMassKilograms.data();
    const double* ironData = columns.surfaceIronMassKilograms.data();
    const double* crustEnergyData = columns.crustInternalEnergyJoules.data();
    const double* crustTemperatureData = columns.crustTemperatureKelvin.data();
    const double* liquidFractionData = columns.surfaceLiquidFraction.data();
    for (std::size_t index = beginIndex; index < vectorEnd; index += laneCount) {
        const auto basalt = highway::LoadU(doubleTag, basaltData + index);
        const auto felsic = highway::LoadU(doubleTag, felsicData + index);
        const auto iron = highway::LoadU(doubleTag, ironData + index);
        const auto totalCrustMass = highway::Add(highway::Add(basalt, felsic), iron);
        const auto crustEnergy = highway::LoadU(doubleTag, crustEnergyData + index);
        if (highway::AllTrue(doubleTag, highway::Gt(totalCrustMass, zero))) {
            const auto felsicFraction = highway::Clamp(highway::Div(felsic, totalCrustMass), zero, one);
            const auto ironFraction = highway::Clamp(highway::Div(iron, totalCrustMass), zero, one);
            const auto phase = evaluateCrustPhasePropertiesHighway(felsicFraction, ironFraction);
            const auto specificEnthalpy = highway::Div(crustEnergy, totalCrustMass);
            const auto solidusEnthalpy =
                highway::Mul(phase.specificHeatJoulesPerKilogramKelvin, phase.solidusTemperatureKelvin);
            const auto solidCrust =
                highway::And(highway::Gt(specificEnthalpy, zero), highway::Le(specificEnthalpy, solidusEnthalpy));
            if (highway::AllTrue(doubleTag, solidCrust)) {
                const auto expectedTemperature =
                    highway::Div(specificEnthalpy, phase.specificHeatJoulesPerKilogramKelvin);
                const auto temperatureError = highway::Abs(
                    highway::Sub(highway::LoadU(doubleTag, crustTemperatureData + index), expectedTemperature));
                const auto tolerance = highway::MulAdd(relativeToleranceVector, highway::Max(expectedTemperature, one),
                                                       absoluteToleranceVector);
                const auto liquidError = highway::Abs(highway::LoadU(doubleTag, liquidFractionData + index));
                if (!highway::AllTrue(doubleTag, highway::And(highway::Le(temperatureError, tolerance),
                                                              highway::Le(liquidError, liquidToleranceVector)))) {
                    return false;
                }
                continue;
            }
        }
        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
            const std::size_t column = index + lane;
            const double mass = basaltData[column] + felsicData[column] + ironData[column];
            if (mass > 0.0) {
                const double felsicFraction = std::clamp(felsicData[column] / mass, 0.0, 1.0);
                const double ironFraction = std::clamp(ironData[column] / mass, 0.0, 1.0);
                const auto expected =
                    invertCrustSpecificEnthalpy(crustEnergyData[column] / mass, felsicFraction, ironFraction);
                if (std::abs(crustTemperatureData[column] - expected.temperatureKelvin) >
                        relativeTolerance * std::max(expected.temperatureKelvin, 1.0) + absoluteTolerance ||
                    std::abs(liquidFractionData[column] - expected.liquidFraction) > liquidTolerance) {
                    return false;
                }
            } else if (crustEnergyData[column] > 0.0) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline bool arePlanetColumnChunkFieldsValidHighway(const PlanetColumns& columns, std::size_t beginIndex,
                                                                 std::size_t vectorEnd) noexcept {
    if (!validateFinitePositiveDoubleRangeHighway(columns.mantleMassKilograms, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.vegetationCarbonMassKilograms, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.evaporiteThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.sedimentLithificationFraction, beginIndex, vectorEnd, 0.0,
                                                 1.0) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.maficVolcanicEdificeThicknessMeters, beginIndex, vectorEnd,
                                                 0.0, maximumVolcanicEdificeThicknessMeters) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.felsicVolcanicEdificeThicknessMeters, beginIndex, vectorEnd,
                                                 0.0, maximumVolcanicEdificeThicknessMeters) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.glacialErosionDepthMeters, beginIndex, vectorEnd, 0.0,
                                                 maximumGlacialErosionDepthMeters) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.surfaceIronMassKilograms, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalPoreFluidMassKilograms, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalTotalThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalTotalMassPerAreaKilogramsPerSquareMeter, beginIndex,
                                                     vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.crustalAiryElevationMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalHydrostaticMomentKilogramsPerMeter, beginIndex,
                                                     vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalThermalResistanceSquareMeterKelvinPerWatt,
                                                     beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt,
                                                     beginIndex, vectorEnd) ||
        !validateFinitePositiveDoubleRangeHighway(columns.mantleTemperatureKelvin, beginIndex, vectorEnd) ||
        !validateFinitePositiveDoubleRangeHighway(columns.crustTemperatureKelvin, beginIndex, vectorEnd) ||
        !validateFinitePositiveDoubleRangeHighway(columns.surfaceTemperatureKelvin, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.mantleInternalEnergyJoules, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustInternalEnergyJoules, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.surfaceHeatFluxWattsPerSquareMeter, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.basalHeatFluxWattsPerSquareMeter, beginIndex, vectorEnd) ||
        !validateFinitePositiveDoubleRangeHighway(columns.lithosphereThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.basaltThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.felsicThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.elevationMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.cratonicKeelThicknessMeters, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.crustAgeSeconds, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter,
                                                     beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.flexuralDeflectionMeters, beginIndex, vectorEnd) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.brittleDamage, beginIndex, vectorEnd, 0.0,
                                                 maximumBrittleDamageValue) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.lithosphereFabric, beginIndex, vectorEnd, -1.0, 1.0) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.strainRatePerSecond, beginIndex, vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.slabPullLoadKilogramsPerSquareMeter, beginIndex,
                                                     vectorEnd) ||
        !validateFiniteNonNegativeDoubleRangeHighway(columns.slabPullForceNewtonsPerMeter, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.slabPullDirectionEast, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.slabPullDirectionNorth, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.plateVelocityEastMetersPerSecond, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.plateVelocityNorthMetersPerSecond, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.mantleBuoyancyPotentialKelvin, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.mantleVelocityEastMetersPerSecond, beginIndex, vectorEnd) ||
        !validateFiniteDoubleRangeHighway(columns.mantleVelocityNorthMetersPerSecond, beginIndex, vectorEnd) ||
        !validateFiniteBoundedDoubleRangeHighway(columns.surfaceLiquidFraction, beginIndex, vectorEnd, 0.0, 1.0) ||
        !validateCoupledMassWaterAndFloatRangesHighway(columns, beginIndex, vectorEnd) ||
        !validateEnthalpyConsistencyRangeHighway(columns, beginIndex, vectorEnd)) {
        return false;
    }

    const auto& catalog = columns.impactCraters;
    const bool hasMesoscaleBands = !catalog.cellMesoscaleBandFluencePerSquareKilometer.empty();
    for (std::size_t index = beginIndex; index < vectorEnd; ++index) {
        if (!isValidImpactHistoryTrack(catalog.cellImpactHistoryTracks[index])) {
            return false;
        }
        if (hasMesoscaleBands) {
            const float referenceFluence = catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[index];
            if (!std::isfinite(referenceFluence) || referenceFluence < 0.0F) {
                return false;
            }
            const auto& bandFluences = catalog.cellMesoscaleBandFluencePerSquareKilometer[index];
            const auto& bandTracks = catalog.cellMesoscaleBandHistoryTracks[index];
            for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
                if (!std::isfinite(bandFluences[bandIndex]) || bandFluences[bandIndex] < 0.0F ||
                    !isValidImpactHistoryTrack(bandTracks[bandIndex])) {
                    return false;
                }
            }
        }
    }
    for (std::size_t index = beginIndex; index < vectorEnd; ++index) {
        if (!isValidColumnStratigraphyAtIndex(columns, index)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::planetColumns::detail

// Cohesive loop-fused 2-pass Google Highway SIMD Airy/Pratt column isostasy solver (353 lines; see docs/credits.md:
// Google Highway): eliminates Pass 1 via anchor mantle temperature, vectorizes radiogenic continental geotherm and
// cratonic keel softplus in registers, and fuses buoyancy and flexure elevation updates.
#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::planetColumns {
namespace {

// Exact Airy + Pratt local isostatic balance down to common compensation depth Z_c = isostaticCompensationDepthMeters
// (Turcotte & Schubert 2014 Ch. 2 & Ch. 4; Jordan 1978; Schutt & Lesher 2006).
// Loop-fused 2-pass Highway SIMD implementation: subtracting a constant mantle reference anchor T_anchor = T_m[0]
// before subtracting the solid-angle-weighted mean elevation cancels identically (T_m - mean(T_m) == (T_m - T_anchor)
// - mean(T_m - T_anchor)), eliminating the separate Pass-1 mean-temperature scan while preserving exact symmetry
// (T_m[i] - T_m[0] == 0.0 on uniform planets) and 1T == NT bitwise parity.
void computeColumnIsostasyInternal(PlanetColumns& columns, core::WorkQueue* workQueue,
                                   bool preserveFlexuralDeflection) {
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    columns.basaltThicknessMeters.resize(count, 0.0);
    columns.felsicThicknessMeters.resize(count, 0.0);
    if (preserveFlexuralDeflection) {
        columns.flexuralDeflectionMeters.resize(count, 0.0);
    } else {
        columns.flexuralDeflectionMeters.assign(count, 0.0);
    }
    columns.elevationMeters.resize(count, 0.0);
    if (count == 0U) {
        return;
    }

    constexpr double inverseWaterDensity = 1.0 / referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double inverseMantleDensity = 1.0 / referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor =
        referenceWaterDensityKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double keelDensityRatio =
        cratonicKeelDensityDeficitKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double plumeExpansionFactor =
        mantleThermalExpansionCoefficientPerKelvin * isostaticCompensationDepthMeters;
    constexpr double halfThermalExpansion = 0.5 * mantleThermalExpansionCoefficientPerKelvin;
    constexpr double fallbackFelsicConductivity =
        thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
    constexpr double basaltConductivity = thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin;
    constexpr double ironConductivity = thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin;
    const double radiogenicHeatProductionWattsPerCubicMeter =
        computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(columns.elapsedSeconds);

    const double anchorMantleTemperatureKelvin =
        std::isfinite(columns.mantleTemperatureKelvin[0U]) ? columns.mantleTemperatureKelvin[0U] : 1600.0;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = computeDeterministicChunkCount(count, chunkSize);
    DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    DeterministicChunkBuffer<double> chunkWeightedElevation(chunkCount, 0.0);
    double* solidAngleChunkPointer = chunkSolidAngle.data();
    double* weightedElevationPointer = chunkWeightedElevation.data();

    const double* solidAngleData = grid.cellSolidAnglesSteradians.data();
    const double* mantleTemperatureData = columns.mantleTemperatureKelvin.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* waterMassData = columns.waterMassKilograms.data();
    const double* surfaceIceMassData = columns.surfaceIceMassKilograms.data();
    const double* flexuralDeflectionData = columns.flexuralDeflectionMeters.data();
    const double* basaltThicknessData = columns.basaltThicknessMeters.data();
    const double* felsicThicknessData = columns.felsicThicknessMeters.data();
    const double* crustThicknessData = columns.crustalTotalThicknessMeters.data();
    const bool hasThermalResistance = columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size() == count;
    const double* thermalResistanceData = columns.crustalThermalResistanceSquareMeterKelvinPerWatt.data();
    const double* lithosphereThicknessData = columns.lithosphereThicknessMeters.data();
    const double* cratonicKeelData = columns.cratonicKeelThicknessMeters.data();
    const double* crustalAiryElevationData = columns.crustalAiryElevationMeters.data();
    double* elevationOutputData = columns.elevationMeters.data();

    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == count;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    const double* cellAreas = grid.cellAreasSquareMeters.data();

    dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localWeightedElevation{};
            std::size_t columnIndex = beginIndex;
            if (laneCount <= 16U) {
                const auto zeroVector = highway::Zero(doubleTag);
                const auto oneVector = highway::Set(doubleTag, 1.0);
                const auto inverseWaterDensityVector = highway::Set(doubleTag, inverseWaterDensity);
                const auto inverseMantleDensityVector = highway::Set(doubleTag, inverseMantleDensity);
                const auto waterLoadFactorVector = highway::Set(doubleTag, waterLoadFactor);
                const auto maximumLithosphereVector = highway::Set(doubleTag, maximumLithosphereThicknessMeters);
                const auto halfThermalExpansionVector = highway::Set(doubleTag, halfThermalExpansion);
                const auto plumeExpansionVector = highway::Set(doubleTag, plumeExpansionFactor);
                const auto anchorMantleTemperatureVector = highway::Set(doubleTag, anchorMantleTemperatureKelvin);
                const auto keelDensityRatioVector = highway::Set(doubleTag, keelDensityRatio);
                const auto softplusScaleFactorVector = highway::Set(doubleTag, 0.05);
                const auto softplusUpperLimitVector = highway::Set(doubleTag, 30.0);
                const auto softplusLowerLimitVector = highway::Set(doubleTag, -30.0);
                const auto radiogenicHeatVector = highway::Set(doubleTag, radiogenicHeatProductionWattsPerCubicMeter);
                const auto twoThirdsVector = highway::Set(doubleTag, 2.0 / 3.0);
                const auto twoVector = highway::Set(doubleTag, 2.0);
                const auto fallbackConductivityVector = highway::Set(doubleTag, fallbackFelsicConductivity);
                const auto inverseFallbackConductivityVector =
                    highway::Set(doubleTag, 1.0 / fallbackFelsicConductivity);
                const auto inverseBasaltConductivityVector = highway::Set(doubleTag, 1.0 / basaltConductivity);
                const auto minimumConductivityVector = highway::Set(doubleTag, 0.25);
                const auto ironConductivityVector = highway::Set(doubleTag, ironConductivity);
                const auto minimumResistanceVector = highway::Set(doubleTag, 1.0e-6);
                HighwayCompensatedAccumulator solidAngleAccumulator(doubleTag);
                HighwayCompensatedAccumulator weightedElevationAccumulator(doubleTag);

                for (; columnIndex + laneCount <= endIndex; columnIndex += laneCount) {
                    const auto areaVector =
                        hasInverseAreas
                            ? highway::LoadU(doubleTag, inverseAreas + columnIndex)
                            : highway::IfThenElseZero(
                                  highway::Gt(highway::LoadU(doubleTag, cellAreas + columnIndex), zeroVector),
                                  highway::Div(oneVector, highway::LoadU(doubleTag, cellAreas + columnIndex)));
                    const auto waterMassVector = highway::LoadU(doubleTag, waterMassData + columnIndex);
                    const auto hasWaterMask = highway::Gt(waterMassVector, zeroVector);
                    const auto rawWaterThickness =
                        highway::Mul(highway::Mul(waterMassVector, areaVector), inverseWaterDensityVector);
                    auto effectiveWaterThickness = rawWaterThickness;
                    if (preserveFlexuralDeflection) {
                        const auto flexureVector = highway::LoadU(doubleTag, flexuralDeflectionData + columnIndex);
                        const auto flexedWater =
                            highway::Max(zeroVector, highway::Add(rawWaterThickness, flexureVector));
                        effectiveWaterThickness = highway::IfThenElse(highway::Gt(rawWaterThickness, zeroVector),
                                                                      flexedWater, rawWaterThickness);
                    }
                    const auto iceMassVector =
                        highway::Max(zeroVector, highway::LoadU(doubleTag, surfaceIceMassData + columnIndex));
                    const auto continentalIceMass = highway::IfThenZeroElse(hasWaterMask, iceMassVector);
                    const auto continentalIceDepression =
                        highway::Mul(highway::Mul(continentalIceMass, areaVector), inverseMantleDensityVector);

                    const auto mantleTemperatureVector = highway::LoadU(doubleTag, mantleTemperatureData + columnIndex);
                    const auto surfaceTemperatureVector =
                        highway::LoadU(doubleTag, surfaceTemperatureData + columnIndex);
                    const auto clampedCrust =
                        highway::Max(zeroVector, highway::LoadU(doubleTag, crustThicknessData + columnIndex));
                    const auto clampedLithosphere =
                        highway::Clamp(highway::LoadU(doubleTag, lithosphereThicknessData + columnIndex), zeroVector,
                                       maximumLithosphereVector);
                    const auto subMohoLid = highway::Max(zeroVector, highway::Sub(clampedLithosphere, clampedCrust));
                    const auto effectiveKeel = highway::Clamp(highway::LoadU(doubleTag, cratonicKeelData + columnIndex),
                                                              zeroVector, subMohoLid);
                    const auto coolingContrast =
                        highway::Max(zeroVector, highway::Sub(mantleTemperatureVector, surfaceTemperatureVector));
                    const auto basaltVector = highway::LoadU(doubleTag, basaltThicknessData + columnIndex);
                    const auto felsicVector = highway::LoadU(doubleTag, felsicThicknessData + columnIndex);
                    const auto effectiveFelsicInLid =
                        highway::Clamp(felsicVector, zeroVector, highway::Min(clampedCrust, clampedLithosphere));
                    auto radiogenicTemperatureRise = zeroVector;
                    const auto hasRadiogenicMask = highway::And(highway::Gt(coolingContrast, zeroVector),
                                                                highway::Gt(effectiveFelsicInLid, zeroVector));
                    if (!highway::AllFalse(doubleTag, hasRadiogenicMask)) {
                        auto effectiveConductivity = fallbackConductivityVector;
                        if (hasThermalResistance) {
                            const auto thermalResistance =
                                highway::LoadU(doubleTag, thermalResistanceData + columnIndex);
                            const auto validResistanceMask = highway::And(highway::Gt(clampedCrust, zeroVector),
                                                                          highway::Gt(thermalResistance, zeroVector));
                            const auto hasSilicateMask = highway::Or(highway::Gt(basaltVector, zeroVector),
                                                                     highway::Gt(felsicVector, zeroVector));
                            const auto crystallineReferenceResistance = highway::Add(
                                highway::Mul(highway::Max(zeroVector, basaltVector), inverseBasaltConductivityVector),
                                highway::Mul(highway::Max(zeroVector, felsicVector),
                                             inverseFallbackConductivityVector));
                            const auto excessBlanketingResistance = highway::Max(
                                zeroVector, highway::Sub(thermalResistance, crystallineReferenceResistance));
                            const auto effectiveResistance =
                                highway::Add(highway::Mul(clampedCrust, inverseFallbackConductivityVector),
                                             excessBlanketingResistance);
                            const auto silicateConductivity = highway::Clamp(
                                highway::Div(clampedCrust, highway::Max(effectiveResistance, minimumResistanceVector)),
                                minimumConductivityVector, fallbackConductivityVector);
                            const auto safeThermalResistance =
                                highway::IfThenElse(validResistanceMask, thermalResistance, oneVector);
                            const auto bareConductivity =
                                highway::Clamp(highway::Div(clampedCrust, safeThermalResistance),
                                               minimumConductivityVector, ironConductivityVector);
                            const auto resolvedConductivity =
                                highway::IfThenElse(hasSilicateMask, silicateConductivity, bareConductivity);
                            effectiveConductivity = highway::IfThenElse(validResistanceMask, resolvedConductivity,
                                                                        fallbackConductivityVector);
                        }
                        const auto rawRadiogenicRise =
                            highway::Div(highway::Mul(radiogenicHeatVector,
                                                      highway::Mul(effectiveFelsicInLid, effectiveFelsicInLid)),
                                         highway::Mul(twoVector, effectiveConductivity));
                        radiogenicTemperatureRise = highway::IfThenElseZero(
                            hasRadiogenicMask, highway::Min(coolingContrast, rawRadiogenicRise));
                    }

                    const auto totalThermalSubsidence = highway::Mul(
                        halfThermalExpansionVector,
                        highway::Sub(highway::Mul(coolingContrast, clampedLithosphere),
                                     highway::Mul(radiogenicTemperatureRise,
                                                  highway::Sub(clampedLithosphere,
                                                               highway::Mul(twoThirdsVector, effectiveFelsicInLid)))));
                    const auto positiveSubMohoMask =
                        highway::And(highway::Gt(clampedLithosphere, zeroVector), highway::Gt(subMohoLid, zeroVector));
                    const auto safeLithosphere =
                        highway::IfThenElse(positiveSubMohoMask, clampedLithosphere, oneVector);
                    const auto subMohoContrast = highway::Sub(coolingContrast, radiogenicTemperatureRise);
                    const auto subMohoThermalSubsidence = highway::IfThenElseZero(
                        positiveSubMohoMask,
                        highway::Mul(highway::Mul(halfThermalExpansionVector, subMohoContrast),
                                     highway::Div(highway::Mul(subMohoLid, subMohoLid), safeLithosphere)));
                    const auto crustalThermalSubsidence =
                        highway::Max(zeroVector, highway::Sub(totalThermalSubsidence, subMohoThermalSubsidence));
                    const auto rawKeelUplift = highway::Mul(keelDensityRatioVector, effectiveKeel);

                    auto netSubMohoSubsidence = subMohoThermalSubsidence;
                    const auto needsSoftplusMask = highway::And(highway::Gt(subMohoThermalSubsidence, zeroVector),
                                                                highway::Gt(rawKeelUplift, zeroVector));
                    if (!highway::AllFalse(doubleTag, needsSoftplusMask)) {
                        const auto transitionScale = highway::Mul(softplusScaleFactorVector, subMohoThermalSubsidence);
                        const auto safeTransitionScale =
                            highway::IfThenElse(needsSoftplusMask, transitionScale, oneVector);
                        const auto difference = highway::Sub(subMohoThermalSubsidence, rawKeelUplift);
                        const auto scaled = highway::Div(difference, safeTransitionScale);
                        const auto clampedScaled =
                            highway::Clamp(scaled, softplusLowerLimitVector, softplusUpperLimitVector);
                        const auto softplusValue = highway::Mul(
                            transitionScale, highway::Log1p(doubleTag, highway::Exp(doubleTag, clampedScaled)));
                        const auto smoothExcess =
                            highway::IfThenElse(highway::Gt(scaled, softplusUpperLimitVector), difference,
                                                highway::IfThenElse(highway::Lt(scaled, softplusLowerLimitVector),
                                                                    zeroVector, softplusValue));
                        netSubMohoSubsidence =
                            highway::IfThenElse(needsSoftplusMask, smoothExcess, subMohoThermalSubsidence);
                    }

                    const auto netTotalThermalSubsidence = highway::Add(crustalThermalSubsidence, netSubMohoSubsidence);
                    const auto plumeThermalElevation = highway::Mul(
                        plumeExpansionVector, highway::Sub(mantleTemperatureVector, anchorMantleTemperatureVector));
                    const auto airyElevation = highway::LoadU(doubleTag, crustalAiryElevationData + columnIndex);
                    const auto rawElevation =
                        highway::Sub(highway::Sub(highway::Sub(highway::Add(airyElevation, plumeThermalElevation),
                                                               netTotalThermalSubsidence),
                                                  highway::Mul(waterLoadFactorVector, effectiveWaterThickness)),
                                     continentalIceDepression);
                    highway::StoreU(rawElevation, doubleTag, elevationOutputData + columnIndex);
                    const auto solidAngleVector = highway::LoadU(doubleTag, solidAngleData + columnIndex);
                    solidAngleAccumulator.accumulate(solidAngleVector);
                    weightedElevationAccumulator.accumulate(highway::Mul(solidAngleVector, rawElevation));
                }
                solidAngleAccumulator.flushInto(localSolidAngle);
                weightedElevationAccumulator.flushInto(localWeightedElevation);
            }
            for (; columnIndex < endIndex; ++columnIndex) {
                const double inverseArea = hasInverseAreas
                                               ? inverseAreas[columnIndex]
                                               : (cellAreas[columnIndex] > 0.0 ? (1.0 / cellAreas[columnIndex]) : 0.0);
                const double rawWaterThickness = waterMassData[columnIndex] * inverseArea * inverseWaterDensity;
                const double effectiveWaterThickness =
                    (preserveFlexuralDeflection && rawWaterThickness > 0.0)
                        ? std::max(0.0, rawWaterThickness + flexuralDeflectionData[columnIndex])
                        : rawWaterThickness;
                const double continentalIceMassKilograms =
                    waterMassData[columnIndex] > 0.0 ? 0.0 : std::max(0.0, surfaceIceMassData[columnIndex]);
                const double continentalIceDepressionMeters =
                    continentalIceMassKilograms * inverseArea * inverseMantleDensity;
                const auto thermalProfile = computeColumnSubMohoThermalProfile(
                    columns, static_cast<std::uint32_t>(columnIndex), crustThicknessData[columnIndex]);
                const double plumeThermalElevationMeters =
                    plumeExpansionFactor * (mantleTemperatureData[columnIndex] - anchorMantleTemperatureKelvin);
                const double rawElevationMeters = crustalAiryElevationData[columnIndex] + plumeThermalElevationMeters -
                                                  thermalProfile.netTotalThermalSubsidenceMeters -
                                                  waterLoadFactor * effectiveWaterThickness -
                                                  continentalIceDepressionMeters;
                elevationOutputData[columnIndex] = rawElevationMeters;
                const double solidAngle = solidAngleData[columnIndex];
                world::accumulate(localSolidAngle, solidAngle);
                world::accumulate(localWeightedElevation, solidAngle * rawElevationMeters);
            }
            solidAngleChunkPointer[chunkIndex] = world::combined(localSolidAngle);
            weightedElevationPointer[chunkIndex] = world::combined(localWeightedElevation);
        });

    const double totalSolidAngle = sumDeterministicChunkTotals(chunkSolidAngle.span());
    const double meanElevationMeters =
        totalSolidAngle > 0.0 ? (sumDeterministicChunkTotals(chunkWeightedElevation.span()) / totalSolidAngle) : 0.0;
    dispatchDeterministicChunks(
        count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto meanElevationVector = highway::Set(doubleTag, meanElevationMeters);
            std::size_t columnIndex = beginIndex;
            if (preserveFlexuralDeflection) {
                for (; columnIndex + laneCount <= endIndex; columnIndex += laneCount) {
                    const auto centered =
                        highway::Sub(highway::LoadU(doubleTag, elevationOutputData + columnIndex), meanElevationVector);
                    highway::StoreU(
                        highway::Add(centered, highway::LoadU(doubleTag, flexuralDeflectionData + columnIndex)),
                        doubleTag, elevationOutputData + columnIndex);
                }
                for (; columnIndex < endIndex; ++columnIndex) {
                    elevationOutputData[columnIndex] =
                        (elevationOutputData[columnIndex] - meanElevationMeters) + flexuralDeflectionData[columnIndex];
                }
            } else {
                for (; columnIndex + laneCount <= endIndex; columnIndex += laneCount) {
                    highway::StoreU(
                        highway::Sub(highway::LoadU(doubleTag, elevationOutputData + columnIndex), meanElevationVector),
                        doubleTag, elevationOutputData + columnIndex);
                }
                for (; columnIndex < endIndex; ++columnIndex) {
                    elevationOutputData[columnIndex] -= meanElevationMeters;
                }
            }
        });
}

} // namespace

void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue) {
    computeColumnIsostasyInternal(columns, workQueue, false);
}

void refreshColumnIsostasyPreservingFlexure(PlanetColumns& columns, core::WorkQueue* workQueue) {
    computeColumnIsostasyInternal(columns, workQueue, true);
}

void refreshColumnCrustalThicknesses(PlanetColumns& columns, core::WorkQueue* workQueue) {
    ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);
    refreshAllDerivedColumnAggregatesFromStratigraphy(columns, workQueue);
    reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
}

} // namespace derivean::simulation::planetColumns

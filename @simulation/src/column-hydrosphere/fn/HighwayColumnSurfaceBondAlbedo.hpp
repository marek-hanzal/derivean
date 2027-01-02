// Portable Google Highway SIMD snow-free surface Bond albedo kernel including vegetated dry-land canopies and boreal
// snow-masking (see docs/credits.md: Google Highway). Matches computeColumnSurfaceBondAlbedoAtIndex with snow == 0.
#pragma once

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <cstddef>

namespace derivean::simulation::columnHydrosphere::detail {

struct HighwaySurfaceBondAlbedoConstants {
    using DoubleTag = hwy::HWY_NAMESPACE::ScalableTag<double>;
    using DoubleVector = hwy::HWY_NAMESPACE::Vec<DoubleTag>;

    DoubleTag doubleTag{};
    DoubleVector zero;
    DoubleVector one;
    DoubleVector two;
    DoubleVector three;
    DoubleVector basaltAlbedo;
    DoubleVector felsicAlbedo;
    DoubleVector ironAlbedo;
    DoubleVector terrestrialSnowAlbedo;
    DoubleVector openOceanAlbedo;
    DoubleVector bareSeaIceAlbedo;
    DoubleVector seaIceColdDelta;
    DoubleVector inverseWaterOpticalDepth;
    DoubleVector seaIceColdLowerTemperature;
    DoubleVector inverseSeaIceColdTemperatureSpan;
    DoubleVector referenceWaterDensity;
    DoubleVector maximumLeafAreaIndex;
    DoubleVector negativeInverseLeafAreaBiomassScale;
    DoubleVector negativeCanopyExtinctionCoefficient;
    DoubleVector woodyTransitionLowerBiomass;
    DoubleVector inverseWoodyTransitionSpan;
    DoubleVector grasslandBondAlbedo;
    DoubleVector woodyAlbedoDelta;
    DoubleVector borealCanopySnowMaskingReduction;

    HighwaySurfaceBondAlbedoConstants() noexcept
        : zero(hwy::HWY_NAMESPACE::Zero(doubleTag)), one(hwy::HWY_NAMESPACE::Set(doubleTag, 1.0)),
          two(hwy::HWY_NAMESPACE::Set(doubleTag, 2.0)), three(hwy::HWY_NAMESPACE::Set(doubleTag, 3.0)),
          basaltAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, thermodynamics::basaltEquationOfState.surfaceBondAlbedo)),
          felsicAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, thermodynamics::felsicEquationOfState.surfaceBondAlbedo)),
          ironAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, thermodynamics::ironEquationOfState.surfaceBondAlbedo)),
          terrestrialSnowAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, terrestrialSnowSurfaceBondAlbedo)),
          openOceanAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, openOceanBondAlbedo)),
          bareSeaIceAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, bareSeaIceBondAlbedo)),
          seaIceColdDelta(hwy::HWY_NAMESPACE::Set(doubleTag, coldSnowCoveredSeaIceBondAlbedo - bareSeaIceBondAlbedo)),
          inverseWaterOpticalDepth(hwy::HWY_NAMESPACE::Set(doubleTag, 1.0 / waterSurfaceAlbedoOpticalDepthMeters)),
          seaIceColdLowerTemperature(hwy::HWY_NAMESPACE::Set(doubleTag, seaIceColdSnowAlbedoTemperatureKelvin)),
          inverseSeaIceColdTemperatureSpan(hwy::HWY_NAMESPACE::Set(
              doubleTag, 1.0 / (seaIceSeawaterFreezingPointKelvin - seaIceColdSnowAlbedoTemperatureKelvin))),
          referenceWaterDensity(
              hwy::HWY_NAMESPACE::Set(doubleTag, planetColumns::referenceWaterDensityKilogramsPerCubicMeter)),
          maximumLeafAreaIndex(hwy::HWY_NAMESPACE::Set(doubleTag, columnBiosphere::maximumLeafAreaIndex)),
          negativeInverseLeafAreaBiomassScale(hwy::HWY_NAMESPACE::Set(
              doubleTag, -1.0 / columnBiosphere::leafAreaIndexBiomassScaleKilogramsPerSquareMeter)),
          negativeCanopyExtinctionCoefficient(
              hwy::HWY_NAMESPACE::Set(doubleTag, -columnBiosphere::canopyBeerLambertExtinctionCoefficient)),
          woodyTransitionLowerBiomass(
              hwy::HWY_NAMESPACE::Set(doubleTag, columnBiosphere::woodyTransitionLowerBiomassKilogramsPerSquareMeter)),
          inverseWoodyTransitionSpan(hwy::HWY_NAMESPACE::Set(
              doubleTag, 1.0 / (columnBiosphere::woodyTransitionUpperBiomassKilogramsPerSquareMeter -
                                columnBiosphere::woodyTransitionLowerBiomassKilogramsPerSquareMeter))),
          grasslandBondAlbedo(hwy::HWY_NAMESPACE::Set(doubleTag, 0.20)),
          woodyAlbedoDelta(hwy::HWY_NAMESPACE::Set(doubleTag, 0.13 - 0.20)),
          borealCanopySnowMaskingReduction(hwy::HWY_NAMESPACE::Set(doubleTag, 0.32)) {
    }
};

[[nodiscard]] inline HighwaySurfaceBondAlbedoConstants::DoubleVector evaluateSnowFreeSurfaceBondAlbedoHighway(
    const HighwaySurfaceBondAlbedoConstants& constants, HighwaySurfaceBondAlbedoConstants::DoubleVector basaltMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector felsicMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIronMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector waterDepthMeters,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIceFraction,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceTemperatureKelvin,
    HighwaySurfaceBondAlbedoConstants::DoubleVector vegetationCarbonDensity) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const auto doubleTag = constants.doubleTag;
    const auto crustMass = highway::Add(highway::Add(basaltMass, felsicMass), surfaceIronMass);
    const auto hasCrust = highway::Gt(crustMass, constants.zero);
    const auto safeCrustMass = highway::IfThenElse(hasCrust, crustMass, constants.one);
    const auto felsicFraction = highway::IfThenElseZero(
        hasCrust, highway::Clamp(highway::Div(felsicMass, safeCrustMass), constants.zero, constants.one));
    const auto ironFraction = highway::IfThenElseZero(
        hasCrust, highway::Clamp(highway::Div(surfaceIronMass, safeCrustMass), constants.zero, constants.one));
    const auto basaltFraction =
        highway::Max(constants.zero, highway::Sub(highway::Sub(constants.one, felsicFraction), ironFraction));
    const auto bareRockAlbedo = highway::MulAdd(
        ironFraction, constants.ironAlbedo,
        highway::MulAdd(felsicFraction, constants.felsicAlbedo, highway::Mul(basaltFraction, constants.basaltAlbedo)));

    const auto hasWater = highway::Gt(waterDepthMeters, constants.zero);
    const auto clampedIceFraction = highway::IfThenElseZero(
        highway::IsFinite(surfaceIceFraction), highway::Clamp(surfaceIceFraction, constants.zero, constants.one));
    auto dryBaseAlbedo = bareRockAlbedo;
    auto effectiveSnowAlbedo = constants.terrestrialSnowAlbedo;
    const auto hasDryVegetation =
        highway::AndNot(hasWater, highway::And(highway::IsFinite(vegetationCarbonDensity),
                                               highway::Gt(vegetationCarbonDensity, constants.zero)));
    if (!highway::AllFalse(doubleTag, hasDryVegetation)) {
        const auto density = highway::IfThenElseZero(hasDryVegetation, vegetationCarbonDensity);
        const auto leafAreaIndex = highway::Clamp(
            highway::Mul(
                constants.maximumLeafAreaIndex,
                highway::Sub(
                    constants.one,
                    highway::Exp(doubleTag, highway::Mul(density, constants.negativeInverseLeafAreaBiomassScale)))),
            constants.zero, constants.maximumLeafAreaIndex);
        const auto canopyCoverFraction = highway::Clamp(
            highway::Sub(
                constants.one,
                highway::Exp(doubleTag, highway::Mul(constants.negativeCanopyExtinctionCoefficient, leafAreaIndex))),
            constants.zero, constants.one);
        const auto woodyStep = highway::Clamp(highway::Mul(highway::Sub(density, constants.woodyTransitionLowerBiomass),
                                                           constants.inverseWoodyTransitionSpan),
                                              constants.zero, constants.one);
        const auto woodyFraction = highway::Mul(highway::Mul(woodyStep, woodyStep),
                                                highway::NegMulAdd(constants.two, woodyStep, constants.three));
        const auto canopyAlbedo =
            highway::MulAdd(woodyFraction, constants.woodyAlbedoDelta, constants.grasslandBondAlbedo);
        const auto vegetatedAlbedo =
            highway::MulAdd(canopyCoverFraction, highway::Sub(canopyAlbedo, bareRockAlbedo), bareRockAlbedo);
        const auto maskedSnowAlbedo =
            highway::NegMulAdd(constants.borealCanopySnowMaskingReduction,
                               highway::Mul(woodyFraction, canopyCoverFraction), constants.terrestrialSnowAlbedo);
        dryBaseAlbedo = highway::IfThenElse(hasDryVegetation, vegetatedAlbedo, bareRockAlbedo);
        effectiveSnowAlbedo = highway::IfThenElse(hasDryVegetation, maskedSnowAlbedo, constants.terrestrialSnowAlbedo);
    }
    const auto dryLandAlbedo =
        highway::MulAdd(clampedIceFraction, highway::Sub(effectiveSnowAlbedo, dryBaseAlbedo), dryBaseAlbedo);

    const auto waterStepParameter = highway::Clamp(highway::Mul(waterDepthMeters, constants.inverseWaterOpticalDepth),
                                                   constants.zero, constants.one);
    const auto waterOpticalCoverage =
        highway::Mul(highway::Mul(waterStepParameter, waterStepParameter),
                     highway::NegMulAdd(constants.two, waterStepParameter, constants.three));
    const auto coldStepParameter =
        highway::Clamp(highway::Mul(highway::Sub(surfaceTemperatureKelvin, constants.seaIceColdLowerTemperature),
                                    constants.inverseSeaIceColdTemperatureSpan),
                       constants.zero, constants.one);
    const auto coldSnowWeight = highway::Sub(
        constants.one, highway::Mul(highway::Mul(coldStepParameter, coldStepParameter),
                                    highway::NegMulAdd(constants.two, coldStepParameter, constants.three)));
    const auto seaIceAlbedo = highway::MulAdd(coldSnowWeight, constants.seaIceColdDelta, constants.bareSeaIceAlbedo);
    const auto aquaticAlbedo = highway::MulAdd(
        clampedIceFraction, highway::Sub(seaIceAlbedo, constants.openOceanAlbedo), constants.openOceanAlbedo);
    const auto wetSurfaceAlbedo =
        highway::MulAdd(waterOpticalCoverage, highway::Sub(aquaticAlbedo, bareRockAlbedo), bareRockAlbedo);

    return highway::IfThenElse(hasWater, wetSurfaceAlbedo, dryLandAlbedo);
}

[[nodiscard]] inline HighwaySurfaceBondAlbedoConstants::DoubleVector evaluateSnowFreeAbioticSurfaceBondAlbedoHighway(
    const HighwaySurfaceBondAlbedoConstants& constants, HighwaySurfaceBondAlbedoConstants::DoubleVector basaltMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector felsicMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIronMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector waterDepthMeters,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIceFraction,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceTemperatureKelvin) noexcept {
    return evaluateSnowFreeSurfaceBondAlbedoHighway(constants, basaltMass, felsicMass, surfaceIronMass,
                                                    waterDepthMeters, surfaceIceFraction, surfaceTemperatureKelvin,
                                                    constants.zero);
}

inline void accumulateSnowFreeBareBondAlbedoRangeHighway(const planetColumns::PlanetColumns& columns,
                                                         const double* latitudeFactorData, std::size_t beginIndex,
                                                         std::size_t endIndex,
                                                         world::CompensatedSum& insolationSolidAngleSum,
                                                         world::CompensatedSum& weightedBareAlbedoSum) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const double* solidAngles = grid.cellSolidAnglesSteradians.data();
    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const double* basaltMassData = columns.basaltMassKilograms.data();
    const double* felsicMassData = columns.felsicMassKilograms.data();
    const double* ironMassData = columns.surfaceIronMassKilograms.data();
    const double* waterMassData = columns.waterMassKilograms.data();
    const double* surfaceIceFractionData = columns.surfaceIceFraction.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* vegetationCarbonData = columns.vegetationCarbonMassKilograms.size() == cellCount
                                             ? columns.vegetationCarbonMassKilograms.data()
                                             : nullptr;

    const HighwaySurfaceBondAlbedoConstants albedoConstants{};
    const auto doubleTag = albedoConstants.doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto zero = albedoConstants.zero;

    std::size_t columnIndex = beginIndex;
    if (laneCount <= 16U) {
        planetColumns::HighwayCompensatedAccumulator insolationAccumulator(doubleTag);
        planetColumns::HighwayCompensatedAccumulator bareAlbedoAccumulator(doubleTag);
        for (; columnIndex + laneCount <= endIndex; columnIndex += laneCount) {
            const auto area = highway::LoadU(doubleTag, cellAreas + columnIndex);
            const auto hasArea = highway::Gt(area, zero);
            const auto safeArea = highway::IfThenElse(hasArea, area, albedoConstants.one);
            const auto waterDepth = highway::IfThenElseZero(
                hasArea, highway::Div(highway::LoadU(doubleTag, waterMassData + columnIndex),
                                      highway::Mul(safeArea, albedoConstants.referenceWaterDensity)));
            const auto vegetationCarbonDensity =
                vegetationCarbonData != nullptr
                    ? highway::IfThenElseZero(
                          hasArea,
                          highway::Div(highway::LoadU(doubleTag, vegetationCarbonData + columnIndex), safeArea))
                    : zero;
            const auto bareAlbedo = evaluateSnowFreeSurfaceBondAlbedoHighway(
                albedoConstants, highway::LoadU(doubleTag, basaltMassData + columnIndex),
                highway::LoadU(doubleTag, felsicMassData + columnIndex),
                highway::LoadU(doubleTag, ironMassData + columnIndex), waterDepth,
                highway::LoadU(doubleTag, surfaceIceFractionData + columnIndex),
                highway::LoadU(doubleTag, surfaceTemperatureData + columnIndex), vegetationCarbonDensity);
            const auto solidAngle = highway::LoadU(doubleTag, solidAngles + columnIndex);
            const auto insolationWeight =
                latitudeFactorData != nullptr
                    ? highway::Mul(solidAngle, highway::LoadU(doubleTag, latitudeFactorData + columnIndex))
                    : solidAngle;
            insolationAccumulator.accumulate(insolationWeight);
            bareAlbedoAccumulator.accumulate(highway::Mul(insolationWeight, bareAlbedo));
        }
        insolationAccumulator.flushInto(insolationSolidAngleSum);
        bareAlbedoAccumulator.flushInto(weightedBareAlbedoSum);
    }
    for (; columnIndex < endIndex; ++columnIndex) {
        const double bareAlbedo = computeColumnSurfaceBondAlbedoAtIndex(columns, columnIndex, 0.0);
        const double insolationWeight =
            solidAngles[columnIndex] * (latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0);
        world::accumulate(insolationSolidAngleSum, insolationWeight);
        world::accumulate(weightedBareAlbedoSum, insolationWeight * bareAlbedo);
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail

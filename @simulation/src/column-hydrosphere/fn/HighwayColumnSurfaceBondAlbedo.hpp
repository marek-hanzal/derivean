// Portable Google Highway SIMD snow-free abiotic surface Bond albedo kernel (see docs/credits.md: Google Highway).
// Matches computeColumnSurfaceBondAlbedoAtIndex with terrestrialSnowCoverFraction == 0 and vegetationCarbon == 0.
#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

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
              hwy::HWY_NAMESPACE::Set(doubleTag, planetColumns::referenceWaterDensityKilogramsPerCubicMeter)) {
    }
};

[[nodiscard]] inline HighwaySurfaceBondAlbedoConstants::DoubleVector evaluateSnowFreeAbioticSurfaceBondAlbedoHighway(
    const HighwaySurfaceBondAlbedoConstants& constants, HighwaySurfaceBondAlbedoConstants::DoubleVector basaltMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector felsicMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIronMass,
    HighwaySurfaceBondAlbedoConstants::DoubleVector waterDepthMeters,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceIceFraction,
    HighwaySurfaceBondAlbedoConstants::DoubleVector surfaceTemperatureKelvin) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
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

    const auto clampedIceFraction = highway::IfThenElseZero(
        highway::IsFinite(surfaceIceFraction), highway::Clamp(surfaceIceFraction, constants.zero, constants.one));
    const auto dryLandAlbedo = highway::MulAdd(
        clampedIceFraction, highway::Sub(constants.terrestrialSnowAlbedo, bareRockAlbedo), bareRockAlbedo);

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

    return highway::IfThenElse(highway::Gt(waterDepthMeters, constants.zero), wetSurfaceAlbedo, dryLandAlbedo);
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
            const auto waterDepth = highway::IfThenElseZero(
                hasArea, highway::Div(highway::LoadU(doubleTag, waterMassData + columnIndex),
                                      highway::Mul(highway::IfThenElse(hasArea, area, albedoConstants.one),
                                                   albedoConstants.referenceWaterDensity)));
            const auto needsVegetationCheck =
                vegetationCarbonData != nullptr
                    ? highway::AndNot(highway::Gt(waterDepth, zero),
                                      highway::Gt(highway::LoadU(doubleTag, vegetationCarbonData + columnIndex), zero))
                    : highway::FirstN(doubleTag, 0U);
            if (!highway::AllFalse(doubleTag, needsVegetationCheck)) {
                for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                    const std::size_t laneColumn = columnIndex + lane;
                    const double bareAlbedo = computeColumnSurfaceBondAlbedoAtIndex(columns, laneColumn, 0.0);
                    const double insolationWeight =
                        solidAngles[laneColumn] *
                        (latitudeFactorData != nullptr ? latitudeFactorData[laneColumn] : 1.0);
                    world::accumulate(insolationSolidAngleSum, insolationWeight);
                    world::accumulate(weightedBareAlbedoSum, insolationWeight * bareAlbedo);
                }
                continue;
            }
            const auto bareAlbedo = evaluateSnowFreeAbioticSurfaceBondAlbedoHighway(
                albedoConstants, highway::LoadU(doubleTag, basaltMassData + columnIndex),
                highway::LoadU(doubleTag, felsicMassData + columnIndex),
                highway::LoadU(doubleTag, ironMassData + columnIndex), waterDepth,
                highway::LoadU(doubleTag, surfaceIceFractionData + columnIndex),
                highway::LoadU(doubleTag, surfaceTemperatureData + columnIndex));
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

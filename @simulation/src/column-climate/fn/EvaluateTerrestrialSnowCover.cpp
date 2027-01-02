// Google Highway SIMD terrestrial snow-cover equilibrium and insolation-weighted bare-albedo evaluator (see
// docs/credits.md: Google Highway). Vectorizes snow-free/abiotic albedo lanes with HighwayCompensatedAccumulator and
// evaluates cryosphere equilibrium only on sub-threshold cold land lanes (1T == NT bitwise parity).
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/HumidityRadiativeForcingHelpers.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-hydrosphere/fn/HighwayColumnSurfaceBondAlbedo.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <vector>

namespace derivean::simulation::columnClimate {
namespace {

struct AlbedoChunkTotals {
    double insolationSolidAngle = 0.0;
    double weightedBareAlbedo = 0.0;
};

} // namespace

double evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
    const planetColumns::PlanetColumns& columns, std::span<const double> latitudeInsolationFactors,
    bool atmosphereActive, double totalSpatialSurfaceWaterMassKilograms,
    std::vector<double>& terrestrialSnowCoverFractionOut, core::WorkQueue* workQueue,
    LateralClimateSurfaceScan* surfaceScanOut, double precomputedMeanSurfaceTemperatureKelvin) {
    if (!columns.grid || columns.columnCount() == 0U) {
        terrestrialSnowCoverFractionOut.clear();
        return 0.0;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    terrestrialSnowCoverFractionOut.resize(cellCount);

    const double meanSurfaceTemperature =
        (precomputedMeanSurfaceTemperatureKelvin > 0.0 && std::isfinite(precomputedMeanSurfaceTemperatureKelvin))
            ? precomputedMeanSurfaceTemperatureKelvin
            : planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.surfaceTemperatureKelvin, 288.0, activeWorkQueue);
    LateralClimateSurfaceScan& surfaceScan =
        surfaceScanOut != nullptr ? *surfaceScanOut : detail::acquireThreadLocalLateralClimateSurfaceScan();
    detail::scanLateralClimateSurfaceStateInto(columns, atmosphereActive, meanSurfaceTemperature,
                                               totalSpatialSurfaceWaterMassKilograms, surfaceScan, activeWorkQueue);
    const double surfacePressurePascals =
        atmosphereActive ? std::max(0.0, columns.atmosphere.surfacePressurePascals) : 0.0;
    const double pressureActivation =
        math::evaluateSmoothStep(0.0, lapseRatePressureActivationUpperPascals, surfacePressurePascals);
    const double referenceSaturationPressure = columnAtmosphere::computeWaterSaturationVaporPressurePascals(
        columnHydrosphere::referenceEvaporationTemperatureKelvin);
    const double referenceOceanPrecipitationRate = detail::computeReferenceOceanPrecipitationRateMetersPerSecond(
        surfaceScan, surfacePressurePascals, referenceSaturationPressure);
    const bool allowTerrestrialSnow = atmosphereActive && !columns.parameters.uniformInsolationControl &&
                                      surfaceScan.hasCondensedSurfaceWater && (referenceOceanPrecipitationRate > 0.0);
    const bool hasLatitudeFactors = latitudeInsolationFactors.size() == cellCount;
    const double meanCommittedPrecipitableWater =
        allowTerrestrialSnow
            ? (surfaceScan.hasMeanCommittedPrecipitableWater
                   ? surfaceScan.meanCommittedPrecipitableWaterKilogramsPerSquareMeter
                   : detail::computeAreaWeightedMeanCommittedPrecipitableWater(columns, activeWorkQueue))
            : 0.0;
    const float* committedMoistureData =
        (meanCommittedPrecipitableWater > 0.0 &&
         columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() == cellCount)
            ? columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.data()
            : nullptr;

    const auto dualTopology =
        (allowTerrestrialSnow && committedMoistureData == nullptr) ? acquireVoronoiDualEdgeTopology(grid) : nullptr;
    const double* solidAngles = grid.cellSolidAnglesSteradians.data();
    const double* cellAreas = grid.cellAreasSquareMeters.data();
    const double* latitudeFactors = hasLatitudeFactors ? latitudeInsolationFactors.data() : nullptr;
    const double* basaltMassData = columns.basaltMassKilograms.data();
    const double* felsicMassData = columns.felsicMassKilograms.data();
    const double* ironMassData = columns.surfaceIronMassKilograms.data();
    const double* waterDepthData = surfaceScan.waterDepthMeters.data();
    const double* surfaceIceFractionData = columns.surfaceIceFraction.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* vegetationCarbonData = columns.vegetationCarbonMassKilograms.size() == cellCount
                                             ? columns.vegetationCarbonMassKilograms.data()
                                             : nullptr;
    double* snowOutData = terrestrialSnowCoverFractionOut.data();

    planetColumns::DeterministicChunkBuffer<AlbedoChunkTotals> chunkTotalsBuffer(chunkCount);
    AlbedoChunkTotals* chunkTotals = chunkTotalsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const columnHydrosphere::detail::HighwaySurfaceBondAlbedoConstants albedoConstants{};
            const auto doubleTag = albedoConstants.doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto zero = albedoConstants.zero;
            const auto snowfallUpperTemperature =
                highway::Set(doubleTag, columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin);

            world::CompensatedSum insolationWeightSum{};
            world::CompensatedSum weightedAlbedoSum{};
            planetColumns::HighwayCompensatedAccumulator insolationWeightAccumulator(doubleTag);
            planetColumns::HighwayCompensatedAccumulator weightedAlbedoAccumulator(doubleTag);

            const auto evaluateScalarColumn = [&](std::size_t index) noexcept {
                const bool molten = planetColumns::hasSurfaceAccessiblePercolatingMelt(
                    surfaceTemperatureData[index], columns.surfaceLiquidFraction[index],
                    columns.lithosphereThicknessMeters[index]);
                double committedMoistureRatio = 0.0;
                if (committedMoistureData != nullptr) {
                    const float rawMoisture = committedMoistureData[index];
                    const double localMoisture =
                        (std::isfinite(rawMoisture) && rawMoisture > 0.0F) ? static_cast<double>(rawMoisture) : 0.0;
                    committedMoistureRatio = std::clamp(localMoisture / meanCommittedPrecipitableWater,
                                                        terrestrialSnowMoistureModulationMinimumFactor,
                                                        terrestrialSnowMoistureModulationMaximumFactor);
                }
                const double precomputedLatitudeWeight =
                    dualTopology ? dualTopology->cells[index].snowfallLatitudeMoistureWeight : 0.0;
                const double snowCover = detail::evaluateTerrestrialSnowCoverForLandColumn(
                    surfaceTemperatureData[index], grid.cellDirections[index].coordinateY, waterDepthData[index],
                    molten, allowTerrestrialSnow, referenceOceanPrecipitationRate, pressureActivation,
                    referenceSaturationPressure, committedMoistureRatio, precomputedLatitudeWeight);
                snowOutData[index] = snowCover;
                const double bareAlbedo =
                    columnHydrosphere::computeColumnSurfaceBondAlbedoAtIndex(columns, index, snowCover);
                const double insolationWeight =
                    solidAngles[index] * (latitudeFactors != nullptr ? latitudeFactors[index] : 1.0);
                world::accumulate(insolationWeightSum, insolationWeight);
                world::accumulate(weightedAlbedoSum, insolationWeight * bareAlbedo);
            };

            std::size_t index = beginIndex;
            if (laneCount <= 16U) {
                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto waterDepth = highway::LoadU(doubleTag, waterDepthData + index);
                    const auto surfaceTemperature = highway::LoadU(doubleTag, surfaceTemperatureData + index);
                    const auto hasWater = highway::Gt(waterDepth, zero);
                    const auto needsSnowCheck =
                        allowTerrestrialSnow
                            ? highway::AndNot(hasWater, highway::Lt(surfaceTemperature, snowfallUpperTemperature))
                            : highway::FirstN(doubleTag, 0U);
                    if (!highway::AllFalse(doubleTag, needsSnowCheck)) {
                        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                            evaluateScalarColumn(index + lane);
                        }
                        continue;
                    }
                    highway::StoreU(zero, doubleTag, snowOutData + index);
                    auto vegetationCarbonDensity = zero;
                    if (vegetationCarbonData != nullptr) {
                        const auto area = highway::LoadU(doubleTag, cellAreas + index);
                        const auto hasArea = highway::Gt(area, zero);
                        vegetationCarbonDensity = highway::IfThenElseZero(
                            hasArea, highway::Div(highway::LoadU(doubleTag, vegetationCarbonData + index),
                                                  highway::IfThenElse(hasArea, area, albedoConstants.one)));
                    }
                    const auto bareAlbedo = columnHydrosphere::detail::evaluateSnowFreeSurfaceBondAlbedoHighway(
                        albedoConstants, highway::LoadU(doubleTag, basaltMassData + index),
                        highway::LoadU(doubleTag, felsicMassData + index),
                        highway::LoadU(doubleTag, ironMassData + index), waterDepth,
                        highway::LoadU(doubleTag, surfaceIceFractionData + index), surfaceTemperature,
                        vegetationCarbonDensity);
                    const auto solidAngle = highway::LoadU(doubleTag, solidAngles + index);
                    const auto insolationWeight =
                        latitudeFactors != nullptr
                            ? highway::Mul(solidAngle, highway::LoadU(doubleTag, latitudeFactors + index))
                            : solidAngle;
                    insolationWeightAccumulator.accumulate(insolationWeight);
                    weightedAlbedoAccumulator.accumulate(highway::Mul(insolationWeight, bareAlbedo));
                }
                insolationWeightAccumulator.flushInto(insolationWeightSum);
                weightedAlbedoAccumulator.flushInto(weightedAlbedoSum);
            }
            for (; index < endIndex; ++index) {
                evaluateScalarColumn(index);
            }
            chunkTotals[chunkIndex] = AlbedoChunkTotals{
                .insolationSolidAngle = world::combined(insolationWeightSum),
                .weightedBareAlbedo = world::combined(weightedAlbedoSum),
            };
        });

    world::CompensatedSum totalInsolationWeight{};
    world::CompensatedSum totalWeightedAlbedo{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalInsolationWeight, chunkTotals[chunkIndex].insolationSolidAngle);
        world::accumulate(totalWeightedAlbedo, chunkTotals[chunkIndex].weightedBareAlbedo);
    }
    const double denominator = std::max(world::combined(totalInsolationWeight), 1.0e-12);
    return std::clamp(world::combined(totalWeightedAlbedo) / denominator, 0.0, 0.95);
}

} // namespace derivean::simulation::columnClimate

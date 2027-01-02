#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"

#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/HumidityRadiativeForcingHelpers.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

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
    terrestrialSnowCoverFractionOut.assign(cellCount, 0.0);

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

    planetColumns::DeterministicChunkBuffer<AlbedoChunkTotals> chunkTotalsBuffer(chunkCount);
    AlbedoChunkTotals* chunkTotals = chunkTotalsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum insolationWeightSum{};
            world::CompensatedSum weightedAlbedoSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const bool molten = planetColumns::hasSurfaceAccessiblePercolatingMelt(
                    columns.surfaceTemperatureKelvin[index], columns.surfaceLiquidFraction[index],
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
                const double snowCover = detail::evaluateTerrestrialSnowCoverForLandColumn(
                    columns.surfaceTemperatureKelvin[index], grid.cellDirections[index].coordinateY,
                    surfaceScan.waterDepthMeters[index], molten, allowTerrestrialSnow, referenceOceanPrecipitationRate,
                    pressureActivation, referenceSaturationPressure, committedMoistureRatio);
                terrestrialSnowCoverFractionOut[index] = snowCover;
                const double bareAlbedo =
                    columnHydrosphere::computeColumnSurfaceBondAlbedoAtIndex(columns, index, snowCover);
                const double insolationWeight = grid.cellSolidAnglesSteradians[index] *
                                                (hasLatitudeFactors ? latitudeInsolationFactors[index] : 1.0);
                world::accumulate(insolationWeightSum, insolationWeight);
                world::accumulate(weightedAlbedoSum, insolationWeight * bareAlbedo);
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

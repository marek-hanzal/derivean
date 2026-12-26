#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::columnThermal::detail {

std::shared_ptr<const std::vector<double>> acquireNormalizedLatitudeInsolationFactors(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<std::vector<double>>(grid, [&]() {
        const std::uint32_t count = grid.totalCellCount;
        auto factors = std::make_shared<std::vector<double>>(count, 1.0);
        world::CompensatedSum weightedSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
            const double factor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
            (*factors)[columnIndex] = factor;
            world::accumulate(weightedSum, grid.cellSolidAnglesSteradians[columnIndex] * factor);
            world::accumulate(solidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
        }
        const double totalSolidAngle = world::combined(solidAngleSum);
        const double meanFactor = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 1.0;
        if (meanFactor > 0.0) {
            const double inverseMean = 1.0 / meanFactor;
            for (double& factor : *factors) {
                factor *= inverseMean;
            }
        }
        return factors;
    });
}

void computeNormalizedLatitudeInsolationFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                bool uniformInsolationControl, std::vector<double>& factorsOutput) {
    if (uniformInsolationControl || grid.totalCellCount == 0U) {
        factorsOutput.clear();
        return;
    }
    const auto cachedFactors = acquireNormalizedLatitudeInsolationFactors(grid);
    factorsOutput.assign(cachedFactors->begin(), cachedFactors->end());
}

void populateThermalClimateCirculationFields(const planetColumns::PlanetColumns& columns, double evaluationSeconds,
                                             ThermalEvolutionContext& context, core::WorkQueue* workQueue,
                                             columnClimate::StepClimateTransferCache* stepClimateCache) {
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const auto oceanSignature =
        columnClimate::computeActiveOceanMaskSignature(columns, context.currentMeanSurfaceTemperatureKelvin);
    const bool oceanMaskMatches = stepClimateCache != nullptr &&
                                  oceanSignature.activeCellCount == stepClimateCache->oceanActiveCellCount &&
                                  oceanSignature.maskHash == stepClimateCache->oceanMaskHash;
    const double currentSurfacePressure = columns.atmosphere.surfacePressurePascals;
    const std::uint32_t windOceanCellDelta =
        stepClimateCache != nullptr
            ? ((oceanSignature.activeCellCount > stepClimateCache->windActiveOceanCellCount)
                   ? (oceanSignature.activeCellCount - stepClimateCache->windActiveOceanCellCount)
                   : (stepClimateCache->windActiveOceanCellCount - oceanSignature.activeCellCount))
            : cellCount;
    const bool windOceanCoverageMatches = (static_cast<std::size_t>(windOceanCellDelta) * 50U) <= cellCount;
    const bool windPressureMatches = stepClimateCache != nullptr &&
                                     std::abs(currentSurfacePressure - stepClimateCache->windSurfacePressurePascals) <=
                                         0.02 * std::max(currentSurfacePressure, 1.0);
    const bool canReuseWind =
        stepClimateCache != nullptr && stepClimateCache->hasSurfaceWindField &&
        stepClimateCache->surfaceWindField.windSpeedTenMetersPerSecond.size() == cellCount &&
        stepClimateCache->surfaceWindField.atmosphericEdgeFluxCubicMetersPerSecond.size() == edgeCount &&
        windOceanCoverageMatches && windPressureMatches &&
        std::abs(context.currentMeanSurfaceTemperatureKelvin - stepClimateCache->windMeanSurfaceTemperatureKelvin) <
            2.0;

    if (canReuseWind) {
        context.surfaceWindField = stepClimateCache->surfaceWindField;
    } else {
        context.surfaceWindField =
            columnClimate::evaluateTwoDimensionalSurfaceWind(columns, evaluationSeconds, workQueue, true);
        if (stepClimateCache != nullptr) {
            stepClimateCache->surfaceWindField = context.surfaceWindField;
            stepClimateCache->windMeanSurfaceTemperatureKelvin = context.currentMeanSurfaceTemperatureKelvin;
            stepClimateCache->windSurfacePressurePascals = currentSurfacePressure;
            stepClimateCache->windActiveOceanCellCount = oceanSignature.activeCellCount;
            stepClimateCache->hasSurfaceWindField = true;
        }
    }

    if (context.totalSpatialSurfaceWaterMassKilograms > 0.0) {
        if (canReuseWind && oceanMaskMatches && stepClimateCache->hasOceanCirculationField &&
            stepClimateCache->oceanCirculationField.activeOceanMask.size() == cellCount) {
            context.oceanCirculationField = stepClimateCache->oceanCirculationField;
        } else {
            context.oceanCirculationField =
                columnClimate::evaluatePlanetaryOceanCirculation(columns, context.surfaceWindField, workQueue);
            if (stepClimateCache != nullptr) {
                stepClimateCache->oceanCirculationField = context.oceanCirculationField;
                stepClimateCache->oceanActiveCellCount = oceanSignature.activeCellCount;
                stepClimateCache->oceanMaskHash = oceanSignature.maskHash;
                stepClimateCache->hasOceanCirculationField = true;
            }
        }
    } else {
        context.oceanCirculationField = {};
        if (stepClimateCache != nullptr) {
            stepClimateCache->oceanActiveCellCount = oceanSignature.activeCellCount;
            stepClimateCache->oceanMaskHash = oceanSignature.maskHash;
            stepClimateCache->hasOceanCirculationField = false;
        }
    }
}

} // namespace derivean::simulation::columnThermal::detail

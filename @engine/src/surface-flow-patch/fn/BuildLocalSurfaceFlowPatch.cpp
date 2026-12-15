#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

void resetPatchToInactive(LocalSurfaceFlowPatch& patch) noexcept {
    patch.hasActiveMobileFlow = false;
    patch.maximumLiquidFractionInPatch = 0.0;
    patch.meanAvailableLiquidDepthMeters = 0.0;
    patch.surfaceGravityMetersPerSecondSquared = 0.0;
    patch.cellBaseElevationsMeters.clear();
    patch.cellAvailableLiquidDepthsMeters.clear();
    patch.cellInitialBedsMeters.clear();
    patch.cellIronFractions.clear();
    patch.cellOpenBoundaryMask.clear();
    patch.state.cells.clear();
    patch.state.edgeUnitDischargesSquareMetersPerSecond.clear();
    patch.cumulativeLedger = {};
    patch.snapshot.reset();
}

} // namespace

void initializeLocalSurfaceFlowPatch(LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
                                     glm::dvec3 centerDirectionUnit,
                                     const simulation::time::SimulationClock& initialClock,
                                     std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph,
                                     std::uint64_t explicitPatchRevision) {
    resetPatchToInactive(patch);
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return;
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& grid = *matter.grid;
    const double radiusMeters = matter.reference.meanSurfaceRadiusMeters;
    const double directionLength = glm::length(centerDirectionUnit);
    if (grid.totalCellCount == 0U || fields.radialLayerCount == 0U ||
        fields.surfaceRadiusMeters.size() != grid.totalCellCount || !std::isfinite(radiusMeters) ||
        !(radiusMeters > 0.0) || !std::isfinite(directionLength) || !(directionLength > 0.0)) {
        return;
    }

    const std::uint32_t side = defaultLocalFlowGridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double spacing = defaultLocalFlowCellSpacingMeters;
    const double halfExtent = 0.5 * static_cast<double>(side) * spacing;

    patch.sourceRunIdentity = planetSnapshot.runIdentity;
    patch.sourceMatterRevision = fields.revision;
    patch.planetRadiusMeters = radiusMeters;
    patch.gridSideCells = side;
    patch.cellSpacingMeters = spacing;
    patch.edgeBlendMarginMeters = defaultLocalFlowEdgeBlendMarginMeters;
    patch.centerDirectionUnit = centerDirectionUnit / directionLength;
    buildCanonicalLocalTangentFrame(patch.centerDirectionUnit, patch.eastAxisUnit, patch.southAxisUnit);

    std::vector<std::uint32_t> overlappingColumns;
    collectOverlappingPatchColumns(grid, patch, overlappingColumns);
    if (overlappingColumns.empty()) {
        return;
    }

    std::map<std::uint32_t, AuthoritativeFlowColumnData> columnCache;
    const auto resolveColumn = [&](std::uint32_t columnIndex) -> const AuthoritativeFlowColumnData* {
        if (const auto iterator = columnCache.find(columnIndex); iterator != columnCache.end()) {
            return &iterator->second;
        }
        return &columnCache.emplace(columnIndex, readAuthoritativeFlowColumnData(planetSnapshot, columnIndex))
                    .first->second;
    };

    bool anyOverlappingLiquid = false;
    for (const std::uint32_t columnIndex : overlappingColumns) {
        const auto* data = resolveColumn(columnIndex);
        if (data == nullptr || !data->valid) {
            return;
        }
        anyOverlappingLiquid = anyOverlappingLiquid || (data->availableLiquidDepthMeters > 0.0);
    }
    if (!anyOverlappingLiquid && overlappingColumns.size() == 3U) {
        return;
    }

    if (sharedGraph && sharedGraph->cellAreasSquareMeters.size() == cellCount) {
        patch.sharedGraph = std::move(sharedGraph);
    } else if (!patch.sharedGraph || patch.sharedGraph->cellAreasSquareMeters.size() != cellCount) {
        auto builtGraph = buildRegularGridSurfaceFlowGraph(side, side, spacing);
        if (!builtGraph) {
            return;
        }
        patch.sharedGraph = std::make_shared<const SurfaceFlowGraph>(std::move(*builtGraph));
    }

    patch.cellBaseElevationsMeters.resize(cellCount);
    patch.cellAvailableLiquidDepthsMeters.resize(cellCount);
    patch.cellInitialBedsMeters.resize(cellCount);
    patch.cellIronFractions.resize(cellCount);
    patch.cellOpenBoundaryMask.assign(cellCount, 0U);
    patch.state.cells.resize(cellCount);
    patch.state.edgeUnitDischargesSquareMetersPerSecond.assign(patch.sharedGraph->edges.size(), 0.0);

    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    double maximumMobileDepth = 0.0;
    double maximumLiquidFraction = 0.0;
    world::CompensatedSum gravitySum{};
    world::CompensatedSum availableLiquidDepthSum{};

    for (std::uint32_t row = 0U; row < side; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < side; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * side + column;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / radiusMeters) +
                               patch.southAxisUnit * (localSouth / radiusMeters));
            const core::Vector3Double sphereDirection{direction.x, direction.y, direction.z};
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, sphereDirection, hint);

            std::array<const AuthoritativeFlowColumnData*, 3> vertexColumns{};
            for (std::size_t vertexIndex = 0U; vertexIndex < 3U; ++vertexIndex) {
                vertexColumns[vertexIndex] = resolveColumn(location.vertexCellIndices[vertexIndex]);
                if (vertexColumns[vertexIndex] == nullptr || !vertexColumns[vertexIndex]->valid) {
                    resetPatchToInactive(patch);
                    return;
                }
            }

            const AuthoritativeFlowColumnData interpolated =
                interpolateAuthoritativeFlowColumnData(vertexColumns, location.barycentricWeights);
            const double cellTemperature = std::max(1.0, interpolated.temperatureKelvin);
            const double localLiquidFraction =
                interpolated.availableLiquidDepthMeters > 0.0
                    ? evaluateCellLiquidFraction(cellTemperature,
                                                 interpolated.mixture.firstMeltSolidusTemperatureKelvin,
                                                 interpolated.mixture.liquidusTemperatureKelvin)
                    : 0.0;
            const double activeLayerThickness =
                std::min(interpolated.shellThicknessMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
            double mobileDepth =
                std::min(interpolated.availableLiquidDepthMeters, localLiquidFraction * activeLayerThickness);
            if (!(mobileDepth > defaultWettingThresholdMeters)) {
                mobileDepth = 0.0;
            }
            const double bedElevation = interpolated.elevationMeters - mobileDepth;

            patch.cellBaseElevationsMeters[index] = interpolated.elevationMeters;
            patch.cellAvailableLiquidDepthsMeters[index] = interpolated.availableLiquidDepthMeters;
            patch.cellInitialBedsMeters[index] = bedElevation;
            patch.cellIronFractions[index] = static_cast<float>(interpolated.ironFraction);

            const std::uint32_t rimDistance = std::min({row, side - 1U - row, column, side - 1U - column});
            const bool isOpenBoundary = rimDistance < defaultLocalFlowOpenBoundaryWidthCells &&
                                        mobileDepth > defaultLocalFlowOpenBoundaryMinimumDepthMeters &&
                                        localLiquidFraction >= interpolated.mixture.meltPercolationThreshold;
            patch.cellOpenBoundaryMask[index] = isOpenBoundary ? 1U : 0U;
            double boundaryRelaxation = 0.0;
            if (isOpenBoundary) {
                const double rimFraction = static_cast<double>(defaultLocalFlowOpenBoundaryWidthCells - rimDistance) /
                                           static_cast<double>(defaultLocalFlowOpenBoundaryWidthCells);
                boundaryRelaxation = defaultLocalFlowOpenBoundaryBaseRelaxationPerSecond * rimFraction * rimFraction;
            }

            patch.state.cells[index] = buildInitialSurfaceFlowCellState(
                interpolated, bedElevation, mobileDepth, cellTemperature, localLiquidFraction, boundaryRelaxation);

            maximumMobileDepth = std::max(maximumMobileDepth, mobileDepth);
            maximumLiquidFraction = std::max(maximumLiquidFraction, localLiquidFraction);
            world::accumulate(gravitySum, interpolated.gravityMetersPerSecondSquared);
            world::accumulate(availableLiquidDepthSum, interpolated.availableLiquidDepthMeters);
        }
    }

    if (!(maximumMobileDepth > defaultWettingThresholdMeters)) {
        resetPatchToInactive(patch);
        return;
    }

    patch.maximumLiquidFractionInPatch = maximumLiquidFraction;
    patch.surfaceGravityMetersPerSecondSquared = world::combined(gravitySum) / static_cast<double>(cellCount);
    patch.meanAvailableLiquidDepthMeters = world::combined(availableLiquidDepthSum) / static_cast<double>(cellCount);
    patch.lastSimulationClock = initialClock;
    applyPatchAstronomicalForcing(patch, initialClock);

    patch.solverConfiguration = SurfaceFlowConfiguration{
        .minimumSurfaceThermalSkinMeters = defaultSurfaceThermalSkinMeters,
        .conjugateGradientRelativeTolerance = 1.0e-9,
        .maximumConjugateGradientIterations = 128U,
        .coolDryBedSurface = true,
    };
    patch.hasActiveMobileFlow = true;
    patch.snapshot = publishLocalSurfaceFlowSnapshot(patch, explicitPatchRevision);
}

} // namespace derivean::engine::surfaceFlowPatch

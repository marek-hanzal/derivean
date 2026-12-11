#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"

#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/EvaluateColumnIsostasy.hpp"
#include "planetary-isostasy/fn/SummarizePlanetaryIsostasy.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::planetaryIsostasy {

namespace {

[[nodiscard]] bool areIsostasyCellInputsFinite(const secularThermal::SecularThermalCellState& thermalCell,
                                               const crustEvolution::CrustCellState& crustCell) noexcept {
    return std::isfinite(thermalCell.surfaceTemperatureKelvin) &&
           std::isfinite(thermalCell.mantlePotentialTemperatureKelvin) &&
           std::isfinite(thermalCell.mantleMeltFraction) &&
           std::isfinite(thermalCell.thermalLithosphereThicknessMeters) &&
           std::isfinite(crustCell.oceanicBasaltMassPerSquareMeter) &&
           std::isfinite(crustCell.continentalFelsicMassPerSquareMeter) &&
           std::isfinite(crustCell.sedimentMassPerSquareMeter) && std::isfinite(crustCell.crustThicknessMeters) &&
           std::isfinite(crustCell.crustMeanTemperatureKelvin);
}

// Distributes each subducting trench edge's integrated slab-pull load conservatively across the elastic flexural width
// (alpha_flex = 70 km) so the global integrated trench volume deficit stays mesh-independent across coarse and fine
// grids.
[[nodiscard]] bool accumulateDistributedTrenchForces(const sphere::VoronoiSphereGrid& grid,
                                                     const crustEvolution::CrustPlanetState& crustState,
                                                     bool activeIsostasy,
                                                     std::vector<double>& distributedSlabPullForcesNewtons) {
    const std::size_t cellCount = grid.totalCellCount;
    distributedSlabPullForcesNewtons.assign(cellCount, 0.0);
    if (!activeIsostasy || crustState.edges.size() != grid.edges.size()) {
        return true;
    }
    const bool hasAdjacency = grid.cellPolygonVertexCounts.size() == cellCount &&
                              grid.cellIncidentEdgeIndices.size() == cellCount &&
                              grid.cellIncidentEdgeSigns.size() == cellCount;
    constexpr double flexuralSupportRadiusMeters = 2.5 * subductionTrenchFlexuralParameterMeters;

    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& crustEdge = crustState.edges[edgeIndex];
        if (crustEdge.boundaryRole != crustEvolution::CrustBoundaryRole::OceanicSubduction ||
            crustEdge.subductingSide == 0) {
            continue;
        }
        const auto& meshEdge = grid.edges[edgeIndex];
        if (!std::isfinite(crustEdge.slabPullForcePerMeterNewtons) || !std::isfinite(meshEdge.edgeLengthMeters) ||
            meshEdge.edgeLengthMeters < 0.0) {
            return false;
        }
        if (crustEdge.slabPullForcePerMeterNewtons <= 0.0 || meshEdge.edgeLengthMeters <= 0.0) {
            continue;
        }
        const std::uint32_t subductingCell =
            crustEdge.subductingSide < 0 ? meshEdge.firstCellIndex : meshEdge.secondCellIndex;
        const std::uint32_t overridingCell =
            crustEdge.subductingSide < 0 ? meshEdge.secondCellIndex : meshEdge.firstCellIndex;
        if (subductingCell >= cellCount) {
            return false;
        }
        const double edgeForceNewtons = crustEdge.slabPullForcePerMeterNewtons * meshEdge.edgeLengthMeters;
        if (!std::isfinite(edgeForceNewtons)) {
            return false;
        }
        if (!hasAdjacency || grid.cellAreasSquareMeters[subductingCell] >=
                                 meshEdge.edgeLengthMeters * subductionTrenchFlexuralParameterMeters) {
            distributedSlabPullForcesNewtons[subductingCell] += edgeForceNewtons;
            continue;
        }

        // Ultra-fine grid (cell width < alpha_flex): split edge force across subducting cell and subducting-side
        // Voronoi neighbors with normalized exponential flexural weights summing strictly to 1.0.
        std::array<std::uint32_t, 8> targetCells{};
        std::array<double, 8> targetWeights{};
        std::size_t targetCount = 1U;
        targetCells[0U] = subductingCell;
        targetWeights[0U] = 1.0;
        double weightSum = 1.0;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[subductingCell];
        for (std::uint8_t slot = 0U; slot < neighborCount && targetCount < targetCells.size(); ++slot) {
            const std::uint32_t incidentEdgeIndex = grid.cellIncidentEdgeIndices[subductingCell][slot];
            if (incidentEdgeIndex >= grid.edges.size()) {
                continue;
            }
            const auto& incidentEdge = grid.edges[incidentEdgeIndex];
            const std::uint32_t neighborCell = grid.cellIncidentEdgeSigns[subductingCell][slot] > 0
                                                   ? incidentEdge.secondCellIndex
                                                   : incidentEdge.firstCellIndex;
            if (neighborCell == overridingCell || neighborCell >= cellCount ||
                !std::isfinite(incidentEdge.centerDistanceMeters) || incidentEdge.centerDistanceMeters <= 0.0 ||
                incidentEdge.centerDistanceMeters > flexuralSupportRadiusMeters) {
                continue;
            }
            const double weight =
                std::exp(-incidentEdge.centerDistanceMeters / subductionTrenchFlexuralParameterMeters);
            targetCells[targetCount] = neighborCell;
            targetWeights[targetCount] = weight;
            weightSum += weight;
            ++targetCount;
        }
        const double inverseWeightSum = 1.0 / weightSum;
        for (std::size_t targetIndex = 0U; targetIndex < targetCount; ++targetIndex) {
            distributedSlabPullForcesNewtons[targetCells[targetIndex]] +=
                edgeForceNewtons * (targetWeights[targetIndex] * inverseWeightSum);
        }
    }
    return true;
}

} // namespace

PlanetaryIsostasyPlanetState initializePlanetaryIsostasyState(const sphere::VoronoiSphereGrid& grid) {
    PlanetaryIsostasyPlanetState state{};
    state.cells.resize(grid.totalCellCount);
    if (grid.totalCellCount > 0U && grid.totalSurfaceAreaSquareMeters > 0.0) {
        state.hypsometricAreaFractions[resolveHypsometricBinIndex(0.0)] = 1.0;
    }
    return state;
}

bool advancePlanetaryIsostasyPlanetState(const sphere::VoronoiSphereGrid& grid,
                                         std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                         const crustEvolution::CrustPlanetState& crustState,
                                         double meanMantlePotentialTemperatureKelvin,
                                         double surfaceGravityMetersPerSecondSquared, bool enableMantleConvection,
                                         bool enablePlanetaryIsostasy, double stepDeltaSeconds,
                                         PlanetaryIsostasyPlanetState& state) {
    const std::size_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || !std::isfinite(grid.totalSurfaceAreaSquareMeters) ||
        grid.totalSurfaceAreaSquareMeters <= 0.0 || grid.cellAreasSquareMeters.size() != cellCount ||
        thermalCells.size() != cellCount || crustState.cells.size() != cellCount ||
        !std::isfinite(meanMantlePotentialTemperatureKelvin) || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0) {
        return false;
    }

    const bool hasMatchingPreviousState = state.cells.size() == cellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (!std::isfinite(area) || area <= 0.0 ||
            !areIsostasyCellInputsFinite(thermalCells[cellIndex], crustState.cells[cellIndex])) {
            return false;
        }
        if (hasMatchingPreviousState && !std::isfinite(state.cells[cellIndex].surfaceElevationMeters)) {
            return false;
        }
    }

    const bool activeIsostasy = enablePlanetaryIsostasy && surfaceGravityMetersPerSecondSquared >=
                                                               minimumSurfaceGravityForIsostasyMetersPerSecondSquared;
    std::vector<double> distributedSlabPullForcesNewtons;
    if (!accumulateDistributedTrenchForces(grid, crustState, activeIsostasy, distributedSlabPullForcesNewtons)) {
        return false;
    }

    PlanetaryIsostasyPlanetState candidate = initializePlanetaryIsostasyState(grid);
    const double inverseTotalArea = 1.0 / grid.totalSurfaceAreaSquareMeters;
    double equilibriumAreaSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double previousElevation = hasMatchingPreviousState ? state.cells[cellIndex].surfaceElevationMeters : 0.0;
        PlanetaryIsostasyCellState evaluated = evaluateColumnEquilibriumIsostasy(
            thermalCells[cellIndex], crustState.cells[cellIndex], meanMantlePotentialTemperatureKelvin,
            surfaceGravityMetersPerSecondSquared, distributedSlabPullForcesNewtons[cellIndex],
            grid.cellAreasSquareMeters[cellIndex], enableMantleConvection, enablePlanetaryIsostasy);
        if (!std::isfinite(evaluated.equilibriumElevationMeters) || !std::isfinite(evaluated.mohoDepthMeters)) {
            return false;
        }
        if (!enablePlanetaryIsostasy) {
            evaluated.equilibriumElevationMeters = previousElevation;
            evaluated.surfaceElevationMeters = previousElevation;
            evaluated.isostaticAdjustmentRateMetersPerSecond = 0.0;
        } else {
            evaluated.surfaceElevationMeters = previousElevation;
            equilibriumAreaSum += evaluated.equilibriumElevationMeters * grid.cellAreasSquareMeters[cellIndex];
        }
        candidate.cells[cellIndex] = evaluated;
    }

    if (enablePlanetaryIsostasy) {
        // Deliberate thin-shell area-weighted zero-mean datum (sum A_i * h_i = 0):
        // The planar-column mantle/crust model (H = M / rho, M_m / (4 * pi * R^2)) omits radial spherical-shell
        // curvature (r^2 / R^2), whose volume-equivalent height offset ((R + h)^3 - R^3) / (3 * R^2) - h =
        // h^2 / R + h^3 / (3 * R^2) is ~1.41 m for equal-area +/-3 km relief at R = 6,371 km (O(h / R) ~ 4.7e-4).
        // Using the matching thin-shell datum keeps elevation consistent with column-mass stratigraphy and provides a
        // dry pre-ocean reference-sphere solid-surface datum prior to Phase 3 oceans and sea level.
        const double meanRawEquilibrium = equilibriumAreaSum * inverseTotalArea;
        if (!std::isfinite(meanRawEquilibrium)) {
            return false;
        }
        double relaxedAreaSum = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            auto& cell = candidate.cells[cellIndex];
            cell.equilibriumElevationMeters -= meanRawEquilibrium;
            const double previousElevation = cell.surfaceElevationMeters;
            const double relaxedElevation =
                computeRelaxedIsostaticElevationMeters(previousElevation, cell.equilibriumElevationMeters,
                                                       stepDeltaSeconds, isostaticRelaxationTimescaleSeconds);
            const double adjustmentRate = (relaxedElevation - previousElevation) / stepDeltaSeconds;
            if (!std::isfinite(relaxedElevation) || !std::isfinite(adjustmentRate)) {
                return false;
            }
            cell.surfaceElevationMeters = relaxedElevation;
            cell.isostaticAdjustmentRateMetersPerSecond = adjustmentRate;
            relaxedAreaSum += relaxedElevation * grid.cellAreasSquareMeters[cellIndex];
        }

        // Remove floating-point rounding drift in relaxed elevation mean to maintain exact zero-mean datum.
        const double relaxedMeanDrift = relaxedAreaSum * inverseTotalArea;
        if (!std::isfinite(relaxedMeanDrift)) {
            return false;
        }
        if (std::abs(relaxedMeanDrift) > 0.0) {
            const double rateDriftCorrection = relaxedMeanDrift / stepDeltaSeconds;
            for (auto& cell : candidate.cells) {
                cell.surfaceElevationMeters -= relaxedMeanDrift;
                cell.isostaticAdjustmentRateMetersPerSecond -= rateDriftCorrection;
                if (!std::isfinite(cell.surfaceElevationMeters) ||
                    !std::isfinite(cell.isostaticAdjustmentRateMetersPerSecond)) {
                    return false;
                }
            }
        }
    }

    summarizePlanetaryIsostasyState(grid, crustState, candidate);
    if (!std::isfinite(candidate.meanElevationMeters) || !std::isfinite(candidate.minimumElevationMeters) ||
        !std::isfinite(candidate.maximumElevationMeters)) {
        return false;
    }
    state = std::move(candidate);
    return true;
}

} // namespace derivean::simulation::planetaryIsostasy

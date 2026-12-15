#include "surface-flow-patch/fn/CarryOverLocalSurfaceFlowPatch.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

void buildLocalTangentFrame(glm::dvec3 centerDirectionUnit, glm::dvec3& eastAxisUnit,
                            glm::dvec3& southAxisUnit) noexcept {
    const glm::dvec3 up = glm::normalize(centerDirectionUnit);
    const glm::dvec3 reference = std::abs(up.y) < 0.92 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    eastAxisUnit = glm::normalize(glm::cross(reference, up));
    southAxisUnit = glm::normalize(glm::cross(eastAxisUnit, up));
}

} // namespace

PreviousPatchCarryOver capturePreviousPatchCarryOver(LocalSurfaceFlowPatch& patch, std::uint64_t runIdentity,
                                                     std::uint64_t matterRevision, glm::dvec3 requestedCenterUnit,
                                                     double planetRadiusMeters, std::uint32_t side,
                                                     double cellSpacingMeters) noexcept {
    PreviousPatchCarryOver previous{};
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    const double halfExtentMeters = 0.5 * static_cast<double>(side) * cellSpacingMeters;
    const bool sameWorldState = patch.hasActiveMobileFlow && patch.sourceRunIdentity == runIdentity &&
                                patch.sourceMatterRevision == matterRevision && patch.gridSideCells == side &&
                                patch.cellSpacingMeters == cellSpacingMeters && patch.state.cells.size() == cellCount &&
                                patch.state.edgeUnitDischargesSquareMetersPerSecond.size() == patch.graph.edges.size();
    if (!sameWorldState) {
        return previous;
    }
    const double cosineAngle = std::clamp(glm::dot(patch.centerDirectionUnit, requestedCenterUnit), -1.0, 1.0);
    const double arcDistanceMeters = planetRadiusMeters * std::acos(cosineAngle);
    if (arcDistanceMeters < 1.5 * halfExtentMeters) {
        previous.centerDirectionUnit = patch.centerDirectionUnit;
        previous.eastAxisUnit = patch.eastAxisUnit;
        previous.southAxisUnit = patch.southAxisUnit;
        previous.cells = std::move(patch.state.cells);
        previous.edgeUnitDischarges = std::move(patch.state.edgeUnitDischargesSquareMetersPerSecond);
        previous.valid = true;
    }
    return previous;
}

void configurePatchTangentFrame(LocalSurfaceFlowPatch& patch, const PreviousPatchCarryOver& previous,
                                glm::dvec3 requestedCenterUnit, double planetRadiusMeters,
                                double cellSpacingMeters) noexcept {
    if (!previous.valid) {
        patch.localElapsedSeconds = 0.0;
        patch.centerDirectionUnit = requestedCenterUnit;
        buildLocalTangentFrame(patch.centerDirectionUnit, patch.eastAxisUnit, patch.southAxisUnit);
        return;
    }
    // Snap recentered patch by exact integer cell shifts along the previous world tangent grid so
    // overlapping waves and solidified dunes stay fixed to planet coordinates with zero blurring.
    const double normalDot = std::max(glm::dot(requestedCenterUnit, previous.centerDirectionUnit), 1.0e-6);
    const double scale = planetRadiusMeters / normalDot;
    const double shiftEastCells =
        std::round((glm::dot(requestedCenterUnit, previous.eastAxisUnit) * scale) / cellSpacingMeters);
    const double shiftSouthCells =
        std::round((glm::dot(requestedCenterUnit, previous.southAxisUnit) * scale) / cellSpacingMeters);
    patch.centerDirectionUnit =
        glm::normalize(previous.centerDirectionUnit +
                       previous.eastAxisUnit * ((shiftEastCells * cellSpacingMeters) / planetRadiusMeters) +
                       previous.southAxisUnit * ((shiftSouthCells * cellSpacingMeters) / planetRadiusMeters));
    patch.eastAxisUnit = glm::normalize(
        previous.eastAxisUnit - glm::dot(previous.eastAxisUnit, patch.centerDirectionUnit) * patch.centerDirectionUnit);
    patch.southAxisUnit = glm::normalize(glm::cross(patch.eastAxisUnit, patch.centerDirectionUnit));
}

std::uint32_t locateCarryOverCellIndex(const PreviousPatchCarryOver& previous, glm::dvec3 direction,
                                       double planetRadiusMeters, std::uint32_t side, double cellSpacingMeters,
                                       double halfExtentMeters) noexcept {
    const double normalDot = glm::dot(direction, previous.centerDirectionUnit);
    if (normalDot <= 0.5) {
        return invalidCarriedCellIndex;
    }
    const double scale = planetRadiusMeters / normalDot;
    const double oldEastMeters = glm::dot(direction, previous.eastAxisUnit) * scale;
    const double oldSouthMeters = glm::dot(direction, previous.southAxisUnit) * scale;
    const double continuousColumn = (oldEastMeters + halfExtentMeters) / cellSpacingMeters - 0.5;
    const double continuousRow = (oldSouthMeters + halfExtentMeters) / cellSpacingMeters - 0.5;
    const auto oldColumn = static_cast<std::int64_t>(std::llround(continuousColumn));
    const auto oldRow = static_cast<std::int64_t>(std::llround(continuousRow));
    const auto rim = static_cast<std::int64_t>(defaultLocalFlowOpenBoundaryWidthCells);
    const auto limit = static_cast<std::int64_t>(side) - rim;
    if (oldRow < rim || oldRow >= limit || oldColumn < rim || oldColumn >= limit) {
        return invalidCarriedCellIndex;
    }
    return static_cast<std::uint32_t>(oldRow * static_cast<std::int64_t>(side) + oldColumn);
}

namespace {

[[nodiscard]] double lookupCarriedEdgeDischarge(const simulation::surfaceFlow::SurfaceFlowGraph& graph,
                                                const PreviousPatchCarryOver& previous, std::uint32_t oldFirst,
                                                std::uint32_t oldSecond) noexcept {
    const std::uint32_t begin = graph.cellEdgeOffsets[oldFirst];
    const std::uint32_t end = graph.cellEdgeOffsets[oldFirst + 1U];
    for (std::uint32_t incidence = begin; incidence < end; ++incidence) {
        const std::uint32_t oldEdgeIndex = graph.cellEdgeIndices[incidence];
        const auto& oldEdge = graph.edges[oldEdgeIndex];
        if (oldEdge.firstCellIndex == oldFirst && oldEdge.secondCellIndex == oldSecond) {
            return previous.edgeUnitDischarges[oldEdgeIndex];
        }
        if (oldEdge.firstCellIndex == oldSecond && oldEdge.secondCellIndex == oldFirst) {
            return -previous.edgeUnitDischarges[oldEdgeIndex];
        }
    }
    return 0.0;
}

} // namespace

void populateInitialPatchEdgeDischarges(LocalSurfaceFlowPatch& patch, const PreviousPatchCarryOver& previous,
                                        const std::vector<std::uint32_t>& transferredOldIndices,
                                        const std::vector<glm::dvec3>& initialDischargeVectors) noexcept {
    for (std::size_t edgeIndex = 0U; edgeIndex < patch.graph.edges.size(); ++edgeIndex) {
        const auto& edge = patch.graph.edges[edgeIndex];
        const std::uint32_t oldFirst = transferredOldIndices[edge.firstCellIndex];
        const std::uint32_t oldSecond = transferredOldIndices[edge.secondCellIndex];
        if (previous.valid && oldFirst != invalidCarriedCellIndex && oldSecond != invalidCarriedCellIndex) {
            patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] =
                lookupCarriedEdgeDischarge(patch.graph, previous, oldFirst, oldSecond);
            continue;
        }
        const auto& first = patch.state.cells[edge.firstCellIndex];
        const auto& second = patch.state.cells[edge.secondCellIndex];
        if (first.mobileDepthMeters <= 0.5 || second.mobileDepthMeters <= 0.5) {
            continue;
        }
        const glm::dvec3 edgeAxis =
            (edge.secondCellIndex == edge.firstCellIndex + 1U) ? patch.eastAxisUnit : patch.southAxisUnit;
        const glm::dvec3 meanDischarge =
            0.5 * (initialDischargeVectors[edge.firstCellIndex] + initialDischargeVectors[edge.secondCellIndex]);
        patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = glm::dot(meanDischarge, edgeAxis);
    }
}

} // namespace derivean::engine::surfaceFlowPatch

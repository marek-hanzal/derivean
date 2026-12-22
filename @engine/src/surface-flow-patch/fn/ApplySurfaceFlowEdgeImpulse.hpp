#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Visits each wet interior graph edge with precomputed endpoint directions, unit chord vector, and mean mobile depth.
template <typename VisitWetEdge>
inline void forEachWetSurfaceFlowEdge(const LocalSurfaceFlowPatch& patch, VisitWetEdge&& visitWetEdge) noexcept {
    if (!patch.sharedGraph) {
        return;
    }
    const auto& edges = patch.sharedGraph->edges;
    if (patch.state.edgeUnitDischargesSquareMetersPerSecond.size() != edges.size()) {
        return;
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edges.size(); ++edgeIndex) {
        const auto& edge = edges[edgeIndex];
        const auto& firstCell = patch.state.cells[edge.firstCellIndex];
        const auto& secondCell = patch.state.cells[edge.secondCellIndex];
        if (!(firstCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) ||
            !(secondCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            continue;
        }
        const glm::dvec3 firstDirection = patch.cellDirectionsUnit[edge.firstCellIndex];
        const glm::dvec3 secondDirection = patch.cellDirectionsUnit[edge.secondCellIndex];
        const glm::dvec3 edgeChord = secondDirection - firstDirection;
        const double chordLength = glm::length(edgeChord);
        if (!(chordLength > 1.0e-12)) {
            continue;
        }
        const double meanDepthMeters = 0.5 * (firstCell.mobileDepthMeters + secondCell.mobileDepthMeters);
        visitWetEdge(edgeIndex, edge, firstCell, secondCell, firstDirection, secondDirection, edgeChord / chordLength,
                     meanDepthMeters);
    }
}

// Shared momentum-kick iterator across wet interior graph edges for bolide splash waves and coseismic tsunamis.
template <typename EvaluateEdgeKick>
inline void applyWetSurfaceFlowEdgeMomentumImpulse(LocalSurfaceFlowPatch& patch,
                                                   EvaluateEdgeKick&& evaluateEdgeKick) noexcept {
    forEachWetSurfaceFlowEdge(patch, [&](std::size_t edgeIndex, const simulation::surfaceFlow::SurfaceFlowEdge& edge,
                                         const simulation::surfaceFlow::SurfaceFlowCellState&,
                                         const simulation::surfaceFlow::SurfaceFlowCellState&,
                                         const glm::dvec3& firstDirection, const glm::dvec3& secondDirection,
                                         const glm::dvec3& edgeUnit, double meanDepthMeters) noexcept {
        const double deltaDischarge = evaluateEdgeKick(edge.firstCellIndex, edge.secondCellIndex, firstDirection,
                                                       secondDirection, edgeUnit, meanDepthMeters);
        patch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] += deltaDischarge;
    });
}

} // namespace derivean::engine::surfaceFlowPatch

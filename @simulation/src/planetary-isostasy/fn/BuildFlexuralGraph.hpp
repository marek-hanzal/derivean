#pragma once

#include "planetary-isostasy/schema/CompressedFlexuralGraph.hpp"
#include "planetary-isostasy/schema/FlexuralConductingEdge.hpp"

#include <cstddef>
#include <span>

namespace derivean::simulation::planetaryIsostasy {

// Builds a symmetric flexural conductance graph directly from a single validated undirected conducting edge list:
// uses a branchless 6-tap flat stencil when every vertex has degree <= 6 (all SCVT duals), else compressed sparse rows.
// Returns false without relying on external incidence caches if any diagonal overflows or any edge index is invalid.
[[nodiscard]] bool buildComponentFlexuralGraph(std::size_t componentCellCount,
                                               std::span<const double> componentAreasSquareMeters,
                                               std::span<const FlexuralConductingEdge> componentEdges,
                                               CompressedFlexuralGraph& graphOutput);

// Validates topology bounds, finite positive areas and diagonals, non-negative finite conductances, absence of positive
// self-loops, diagonal consistency with `A_i + sum_j c_ij` within 64 * epsilon relative tolerance, and exact
// bit-for-bit reciprocal symmetry c(u->v) == c(v->u).
[[nodiscard]] bool isCompressedFlexuralGraphValid(std::size_t cellCount, const double* cellAreasSquareMeters,
                                                  const CompressedFlexuralGraph& graph);

} // namespace derivean::simulation::planetaryIsostasy

#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Precomputed 64-byte cache-aligned finite-volume diffusion stencil for one SCVT Voronoi cell.
// Stores dimensionless normalized edge weights (2 * L_e / (d_e * Lambda_max * A_ref)) and exact 48-bit
// double-single relative inverse cell area (A_ref / A_i) so area-weighted q-form fluxes cancel
// bit-identically across every Chebyshev stage (Droniou 2014; Ringler et al. 2010).
struct PlanetMantleDiffusionStencil {
    glm::uvec4 neighborCellIndicesLow{0U, 0U, 0U, 0U};
    // x = neighbor 4, y = neighbor 5, z = incident edge count (<= 6), w = bitmask where bit s is 1 if current cell is edge.firstCellIndex.
    glm::uvec4 neighborCellIndicesHighAndMetadata{0U, 0U, 0U, 0U};
    glm::vec4 normalizedEdgeWeightsLow{0.0f, 0.0f, 0.0f, 0.0f};
    // x = weight 4, y = weight 5, z = relativeInverseAreaHigh (A_ref / A_i), w = relativeInverseAreaLow.
    glm::vec4 normalizedEdgeWeightsHighAndRelativeInverseArea{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation

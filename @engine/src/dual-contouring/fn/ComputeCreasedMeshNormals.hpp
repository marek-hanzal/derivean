#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/DualContouringMesh.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::dualContouring {

// Compute area-weighted vertex normals with connected-component crease splitting around each shared dual vertex and
// deterministic triplanar local texture coordinates.
[[nodiscard]] DualContouringMesh computeCreasedMeshNormals(
    const std::vector<glm::dvec3>& sharedVertexPositionsMeters, const std::vector<std::uint32_t>& sharedTriangleIndices,
    double creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees);

} // namespace derivean::engine::dualContouring

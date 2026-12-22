#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::simulation::crustalImpacts::detail {

[[nodiscard]] bool tryComputeSphericalTriangleBarycentricWeights(const core::Vector3Double& queryDirection,
                                                                 const core::Vector3Double& vertexZero,
                                                                 const core::Vector3Double& vertexOne,
                                                                 const core::Vector3Double& vertexTwo,
                                                                 std::array<double, 3U>& weightsOut) noexcept;

} // namespace derivean::simulation::crustalImpacts::detail

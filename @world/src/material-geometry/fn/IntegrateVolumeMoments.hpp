#pragma once
#include "material-geometry/schema/ExactIntersectionVertex.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include <array>
#include <cstddef>
#include <span>

namespace derivean::world {
[[nodiscard]] ExactVolumeMoments integrateBoxMoments(const ExactPosition& lower, const ExactPosition& upper);
[[nodiscard]] ExactVolumeMoments integrateTetrahedronMoments(const std::array<ExactPosition, 4>& vertices);

// The dropped axis of each face has a nonzero normal component, so projection onto the other two is injective.
[[nodiscard]] ExactVolumeMoments integrateVolumeFaces(std::span<const ExactIntersectionVertex> vertices,
                                                      std::span<const std::size_t> droppedAxes);
} // namespace derivean::world

#pragma once
#include "material-geometry/schema/ExactVolumeIntersection.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <optional>

namespace derivean::world {
// Exact closed intersection of the binary64 inputs. Moments and vertices are relative to originMeters.
// Empty support has no vertices. A face, edge or point touch has vertices and zero moments.
// Returns no value for an invalid input. A zero-width box axis is valid.
[[nodiscard]] std::optional<ExactVolumeIntersection> intersectVolumeMomentsExact(const MaterialVolume& volume,
                                                                                 SpaceBox box,
                                                                                 Vector3Double originMeters);
} // namespace derivean::world

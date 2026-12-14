#pragma once

#include "material-geometry/schema/MaterialVolume.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::test::spatialAccuracy::remap {
inline constexpr world::Vector3Double sharedFirst{0.1, 0.2, 0.3};
inline constexpr world::Vector3Double sharedSecond{1.1, 1.2, 0.3};
inline constexpr world::Vector3Double sharedThird{0.1, 1.2, 1.3};
inline constexpr world::MaterialVolume shiftedRegular{{sharedFirst, sharedSecond, sharedThird, {1.1, 0.2, 1.3}}};
inline constexpr world::MaterialVolume adjacentRight{{sharedFirst, sharedSecond, sharedThird, {0.1, 1.2, 0.3}}};
} // namespace derivean::engine::test::spatialAccuracy::remap

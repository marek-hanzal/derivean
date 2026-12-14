#pragma once
#include "motion-balance/schema/MotionIntegral.hpp"
#include <expected>
#include <string>

namespace derivean::world {
struct MaterialFields;
}

namespace derivean::simulation::motion {
// Supply start for the signed change over both full inventories, including different partitions.
// The origin is a fixed point in the planet frame, common to both ends.
[[nodiscard]] std::expected<MotionIntegral, std::string> integrateMotion(const world::MaterialFields& end,
                                                                         const world::MaterialFields* start = nullptr,
                                                                         world::Vector3Double originMeters = {});
} // namespace derivean::simulation::motion

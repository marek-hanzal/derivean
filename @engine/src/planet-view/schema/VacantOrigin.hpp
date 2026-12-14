#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::engine::planetView {
struct VacantOrigin {
    std::uint64_t runIdentity;
    world::Vector3Double siteMeters;
};
} // namespace derivean::engine::planetView

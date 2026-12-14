#pragma once
#include "matter-exposure/schema/ExposedMatterSurface.hpp"
#include "matter-exposure/schema/SharedMatterFace.hpp"

namespace derivean::world {
struct LocalMatterBoundary {
    std::vector<ExposedMatterSurface> exposed;
    std::vector<SharedMatterFace> contacts;
};
} // namespace derivean::world

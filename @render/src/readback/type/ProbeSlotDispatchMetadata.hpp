#pragma once

#include <glm/vec3.hpp>
#include <cstdint>

namespace derivean::render::simulation {

struct ProbeSlotDispatchMetadata {
    std::uint64_t anchorGeneration = 0ULL;
    glm::vec3 rayOriginMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 rayDirectionUnit{0.0f, 0.0f, -1.0f};
    float domain3RemainderEastMeters = 0.0f;
    float domain3RemainderNorthMeters = 0.0f;
};

} // namespace derivean::render::simulation

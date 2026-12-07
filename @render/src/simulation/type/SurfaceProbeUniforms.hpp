#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct SurfaceProbeUniforms {
    glm::vec4 rayOriginMeters{0.0f, 2.0f, 0.0f, 6371000.0f};
    glm::vec4 rayDirectionUnit{0.0f, 0.0f, -1.0f, engine::gpu::gpuSurfaceProbeMaxDistanceMeters};
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 playerPositionAndPadding{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 domainRemainderEastMeters{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 domainRemainderNorthMeters{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::simulation

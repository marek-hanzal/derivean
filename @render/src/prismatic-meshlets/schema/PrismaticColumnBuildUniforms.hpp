#pragma once

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::prismaticMeshlets {

// Matches Slang PrismaticColumnBuildUniforms (176 bytes, 11 x 16B std140).
struct alignas(16) PrismaticColumnBuildUniforms {
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::ivec4 cellGridOriginAndDimensions{0, 0, 0, 0};
    glm::vec4 observerChartAndMaximumRadiusMeters{0.0f, 0.0f, 0.0f, 128.0f};
    glm::vec4 referenceSpacingAndInnerRadiusMeters{1.0f, 36.0f, 102.0f, 128.0f};
    glm::uvec4 capacityAndPassFlags{8192U, 0U, 0U, 0U};
    glm::vec4 planetRadiusAndReserved{6'371'000.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(PrismaticColumnBuildUniforms) == 176U);

} // namespace derivean::render::prismaticMeshlets

#pragma once

#include <glm/vec4.hpp>

namespace derivean::terrain::prismaticMeshlets {

// Matches Slang PrismaticColumnMeshletVertex (16 bytes, std140).
struct alignas(16) PrismaticColumnMeshletVertex {
    glm::vec4 chartPositionAndCreviceMask{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(PrismaticColumnMeshletVertex) == 16U);

} // namespace derivean::terrain::prismaticMeshlets

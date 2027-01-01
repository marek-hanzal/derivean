#pragma once

#include <glm/vec4.hpp>

namespace derivean::terrain::prismaticMeshlets {

// Matches Slang PrismaticColumnInstanceRecord (64 bytes, 4 x 16B std140).
struct alignas(16) PrismaticColumnInstanceRecord {
    glm::ivec4 cellCoordinateAndMatterClass{0, 0, 0, 0};
    glm::vec4 crownCenterAndRadiusMeters{0.0f, 0.0f, 0.0f, 1.0f};
    glm::vec4 opticalVariationParameters{1.0f, 0.0f, 0.5f, 1.0f};
    glm::vec4 baseLinearAlbedoAndRoughness{0.10f, 0.11f, 0.12f, 0.78f};
};

static_assert(sizeof(PrismaticColumnInstanceRecord) == 64U);

} // namespace derivean::terrain::prismaticMeshlets

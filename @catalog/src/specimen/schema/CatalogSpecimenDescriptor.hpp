#pragma once

#include "specimen/schema/CatalogSpecimenKind.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <string_view>

namespace derivean::catalog {

struct CatalogSpecimenDescriptor {
    CatalogSpecimenKind kind = CatalogSpecimenKind::RockBoulder;
    CatalogSpecimenGroup group = CatalogSpecimenGroup::IndividualPieces;
    std::string_view identifier{};
    std::string_view displayName{};
    std::string_view subtitle{};
    glm::vec3 boundingBoxHalfExtentsMeters{3.0f, 3.0f, 3.0f};
    float plinthRadiusMeters = 5.0f;
    float plinthGridSpacingMeters = 1.0f;
    float defaultCameraDistanceMeters = 9.0f;
    float defaultCameraAzimuthDegrees = 38.0f;
    float defaultCameraElevationDegrees = 24.0f;
    float defaultTargetHeightMeters = 1.5f;
    std::uint32_t defaultMatterClass = 0U;
    bool usesVolumeStackLandform = false;
    bool isMacroLandscape = false;
    std::uint32_t macroReliefRegimeIndex = 0U;
};

} // namespace derivean::catalog

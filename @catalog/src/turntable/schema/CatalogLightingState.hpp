#pragma once

#include "specimen/schema/CatalogSpecimenKind.hpp"

#include <cstdint>

namespace derivean::catalog {

inline constexpr std::uint32_t catalogMaterialOverrideDefault = 0xFFFFFFFFU;

struct CatalogLightingState {
    float sunAzimuthDegrees = 42.0f;
    float sunElevationDegrees = 36.0f;
    float surfaceWetness = 0.0f;
    float cameraExposureScale = 0.94f;
    CatalogLightingPreset activePreset = CatalogLightingPreset::Custom;
    std::uint32_t materialOverrideClass = catalogMaterialOverrideDefault;
    bool clayGeometryMode = false;
};

} // namespace derivean::catalog

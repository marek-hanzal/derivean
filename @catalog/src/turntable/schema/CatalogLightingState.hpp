#pragma once

#include "specimen/schema/CatalogSpecimenKind.hpp"

namespace derivean::catalog {

struct CatalogLightingState {
    float sunAzimuthDegrees = 42.0f;
    float sunElevationDegrees = 36.0f;
    float surfaceWetness = 0.0f;
    float cameraExposureScale = 0.94f;
    CatalogLightingPreset activePreset = CatalogLightingPreset::Custom;
    bool clayGeometryMode = false;
};

} // namespace derivean::catalog

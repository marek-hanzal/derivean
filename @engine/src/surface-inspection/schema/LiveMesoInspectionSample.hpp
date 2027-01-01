#pragma once

#include "surface-inspection/schema/MesoOperatorInspection.hpp"
#include "surface-inspection/schema/MesoTileInspectionStatus.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::engine::surfaceInspection {

// Read-only provenance of the live GPU Meso tile covering one chart point, supplied by @terrain.
struct LiveMesoInspectionSample {
    MesoTileInspectionStatus status = MesoTileInspectionStatus::OutsideActivePool;
    std::int32_t tileEastIndex = 0;
    std::int32_t tileSouthIndex = 0;
    double seedElevationMeters = 0.0;
    double evolvedElevationMeters = 0.0;
    double elevationDeltaMeters = 0.0;
    std::string recipeLabel;
    std::string nearestCatalogRecipeName;
    std::string catalogSpecimenIdentifier;
    double nearestCatalogRecipeSimilarity = 0.0;
    std::vector<MesoOperatorInspection> activeOperators;

    [[nodiscard]] bool operator==(const LiveMesoInspectionSample&) const = default;
};

} // namespace derivean::engine::surfaceInspection

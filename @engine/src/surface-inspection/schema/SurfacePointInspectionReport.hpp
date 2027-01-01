#pragma once

#include "surface-inspection/schema/SurfaceInspectionCameraState.hpp"
#include "surface-inspection/schema/SurfaceInspectionGeology.hpp"
#include "surface-inspection/schema/SurfaceInspectionIsolationKeys.hpp"
#include "surface-inspection/schema/SurfaceInspectionLocation.hpp"
#include "surface-inspection/schema/SurfaceInspectionMaterial.hpp"

#include <cstdint>

namespace derivean::engine::surfaceInspection {

// Complete read-only provenance snapshot of one inspected surface point. Deterministic: repeated queries over the
// same committed state and camera produce bit-identical reports (no wall-clock fields).
struct SurfacePointInspectionReport {
    bool hit = false;
    std::uint64_t worldSeed = 0U;
    double planetaryTimeSeconds = 0.0;
    double planetaryAgeGigayears = 0.0;
    SurfaceInspectionCameraState camera{};
    SurfaceInspectionLocation location{};
    SurfaceInspectionGeology geology{};
    SurfaceInspectionMaterial material{};
    SurfaceInspectionIsolationKeys isolation{};

    [[nodiscard]] bool operator==(const SurfacePointInspectionReport&) const = default;
};

} // namespace derivean::engine::surfaceInspection

#pragma once

#include "surface-anchor-slot/schema/SurfaceAnchorAvailabilityMask.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorSlotScaleBand.hpp"

#include <string>

namespace derivean::engine::surfaceInspection {

// SurfaceAnchorSlot (#666) evaluated at the inspected point for the strongest scale band.
// slotStrength = smooth overlap weight at the point times (1 - natural rest); bandAOverhangActive is true when the
// slot enables undercut/arch carving and the point is drawn by the Band A 3D SDF.
struct SurfaceInspectionAnchorSlot {
    std::string mechanismName;
    surfaceAnchorSlot::SurfaceAnchorAvailabilityFlags availabilityMask =
        surfaceAnchorSlot::surfaceAnchorAvailabilityNone;
    surfaceAnchorSlot::SurfaceAnchorSlotScaleBand scaleBand = surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Medium;
    double scaleMeters = 0.0;
    double influenceRadiusMeters = 0.0;
    double slotStrength = 0.0;
    double featureAmplitudeMeters = 0.0;
    double naturalRestFactor = 0.0;
    bool bandAOverhangActive = false;

    [[nodiscard]] bool operator==(const SurfaceInspectionAnchorSlot&) const = default;
};

} // namespace derivean::engine::surfaceInspection

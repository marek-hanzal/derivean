#pragma once

#include "surface-anchor-slot/schema/SurfaceAnchorAvailabilityMask.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorSlotScaleBand.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {

// Single universal scale-invariant flat pure-data anchor slot contract spanning 0.1 m .. 1,000 m with smooth C^1
// radial overlap (influenceRadiusMeters strictly > coreRadiusMeters, zero hard axis-aligned box boundaries).
struct SurfaceAnchorSlot {
    core::Vector3Double centerMeters{0.0, 0.0, 0.0};
    core::Vector3Double surfaceNormalUnit{0.0, 1.0, 0.0};
    core::Vector3Double tangentAxisUnit{1.0, 0.0, 0.0};
    float coreRadiusMeters = 0.0f;
    float influenceRadiusMeters = 0.0f;
    SurfaceAnchorAvailabilityFlags availabilityMask = surfaceAnchorAvailabilityNone;
    SurfaceAnchorSlotScaleBand scaleBand = SurfaceAnchorSlotScaleBand::Medium;
    float naturalRestWeight = 0.0f;
    float slopeTangent = 0.0f;
    float curvature = 0.0f;
    float bedrockHardness = 0.5f;
    float wetness = 0.0f;
    float featureAmplitudeMeters = 0.0f;
    std::uint64_t deterministicSeed = 0ULL;

    bool operator==(const SurfaceAnchorSlot&) const = default;
};

} // namespace derivean::engine::surfaceAnchorSlot

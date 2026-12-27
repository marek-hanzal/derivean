#pragma once

#include "planet-surface/schema/SurfaceUploadedChunkSignature.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::world {

// Tracks committed versus in-flight static and dynamic chunk upload signatures for zero-copy steady-state frames.
struct PlanetSurfaceUploadState {
    std::vector<SurfaceUploadedChunkSignature> lastUploadedStaticEntrySignatures;
    std::vector<SurfaceUploadedChunkSignature> lastUploadedDynamicEntrySignatures;
    std::vector<SurfaceUploadedChunkSignature> pendingUploadedStaticEntrySignatures;
    std::vector<SurfaceUploadedChunkSignature> pendingUploadedDynamicEntrySignatures;
    std::vector<std::uint8_t> staticOpaqueRoofSuppressionMask;
    std::vector<std::uint8_t> dynamicOpaqueRoofSuppressionMask;
    std::uint64_t lastUploadedStaticEpoch = 0U;
    std::uint64_t pendingUploadedStaticEpoch = 0U;
    bool hasUploadedStaticBuffer = false;
    bool hasUploadedDynamicBuffer = false;
    bool hasPendingStaticUpload = false;
    bool hasPendingDynamicUpload = false;
};

} // namespace derivean::render::world

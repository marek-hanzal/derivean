#pragma once

#include "surface-acoustics/schema/AcousticEnvironmentSnapshot.hpp"
#include "surface-occlusion/schema/SurfaceOcclusionProbeResult.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::application::audio {

// Lightweight per-frame desktop tracking state for acoustic smoothing and transient event edge detection.
struct SurfaceAudioTrackingState {
    engine::surfaceOcclusion::SurfaceOcclusionProbeResult latestOcclusion{};
    engine::surfaceAcoustics::AcousticEnvironmentSnapshot latestAcoustics{};
    bool hasSmoothedOcclusion = false;
    std::uint64_t acousticFrameCounter = 0U;
    std::uint64_t lastSurfaceLandingGeneration = 0U;
    bool hasPreviousExplorerState = false;
    bool previousGrounded = false;
    double previousRadialVelocityMetersPerSecond = 0.0;
    std::size_t previousActiveSeismicWaveCount = 0U;
    std::uint64_t lastInboundBolideEventIdentifier = 0U;
    bool previousInboundBolideImpacted = false;
    std::uint64_t eventSeedCounter = 1U;
};

} // namespace derivean::application::audio

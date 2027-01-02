#pragma once

#include "audio/schema/SurfaceAudioTrackingState.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "procedural-audio/schema/AtmosphericShockWaveEvent.hpp"
#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <array>
#include <cstddef>

namespace derivean::application::audio {

inline constexpr std::size_t maximumDesktopAudioEventsPerFrame = 8U;

struct EvaluatedDesktopAudioUpdate {
    engine::proceduralAudio::ProceduralAudioSceneParameters sceneParameters{};
    std::array<engine::proceduralAudio::SolidImpactEvent, maximumDesktopAudioEventsPerFrame> solidImpacts{};
    std::size_t solidImpactCount = 0U;
    std::array<engine::proceduralAudio::AtmosphericShockWaveEvent, maximumDesktopAudioEventsPerFrame> shockWaves{};
    std::size_t shockWaveCount = 0U;
};

// Evaluates #708 3D signed-distance wind & sound occlusion, #809 24-ray 3D signed-distance acoustic ray-tracing +
// Doppler, and #721 continuous physical scene audio parameters from the committed PlanetFrame and Band A SDF bubble.
[[nodiscard]] EvaluatedDesktopAudioUpdate evaluateDesktopSurfaceAudioUpdate(
    const PlanetFrame* frame,
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField* localSignedDistanceField,
    SurfaceAudioTrackingState& trackingState, double elapsedSeconds, bool audioAudible) noexcept;

} // namespace derivean::application::audio

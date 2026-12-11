#pragma once

namespace derivean::engine::surfaceExplorer {

// Reuse the player's height and width from ancient/original's JoltRuntime.
inline constexpr float surfacePlayerRadiusMeters = 0.31f;
inline constexpr float surfacePlayerHeightMeters = 1.72f;
inline constexpr float surfacePlayerSkinMeters = 0.015f;
// Match Jolt's default contact tolerance when clearing the top face of a walking stair step.
inline constexpr float surfacePlayerContactToleranceMeters = 0.001f;

// Queries include space around the swept character for Jolt's step and floor probes.
inline constexpr double surfaceCollisionTileMarginMeters = 2.0;
// A redirected slide can point anywhere inside the loaded margin. Leave the other half for the body and probes.
inline constexpr double maximumSurfaceCollisionTravelMeters = 0.5 * surfaceCollisionTileMarginMeters;
inline constexpr double maximumSurfaceCollisionStepSeconds = 0.1;

} // namespace derivean::engine::surfaceExplorer

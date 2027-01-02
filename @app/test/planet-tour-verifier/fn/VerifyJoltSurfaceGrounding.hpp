#pragma once

#include "desktop/schema/DesktopScene.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-tour-verifier/schema/JoltCollisionProbeReport.hpp"
#include "planet-tour-verifier/schema/ResolvedTourStopPose.hpp"

#include <cstdint>

namespace derivean::application::planetTour {

// Executes a live GPU-SDF + Jolt CharacterVirtual WALK probe at the stop: settles under gravity onto the 3D surface,
// jumps in place to test dynamic fall catch against Surface Nets JPH::MeshShape, and performs a short micro-walk.
[[nodiscard]] JoltCollisionProbeReport verifyJoltSurfaceGroundingAtStop(
    render::device::GraphicsDevice& graphicsDevice, PresentedFrame& presentedFrame, DesktopScene& scene,
    const ResolvedTourStopPose& pose, std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels);

} // namespace derivean::application::planetTour

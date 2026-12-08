#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyAblationFrameSubmission282(const render::device::GraphicsDevice& graphicsDevice);

// Verifies #144: headless A/B ablation duration completion across canonical stepping ladder
// (100 y, 199 y, 200 y, 10,001 y, 0 y, fractional, and multi-rung spans), explicit elapsed/remainder
// reporting and duration-completion gate enforcement, conservation closure, and independent
// preservation of interactive sub-quantum geological warp accumulation.
bool verifyAblationExperimentDurationAndReporting144(
    const render::device::GraphicsDevice& graphicsDevice
);

} // namespace derivean::application::test

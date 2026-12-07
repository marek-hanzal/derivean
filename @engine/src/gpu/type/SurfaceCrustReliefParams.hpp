#pragma once

#include <array>
#include <cstddef>

namespace derivean::engine::gpu {

constexpr std::size_t kGpuCrustReliefModeCount = 8U;

// Sphere-anchored 3D planetary crust relief wave modes projected into a SurfaceAnchor's local ENU frame
// with FP64-reduced anchor phases so CPU domain init and GPU domain shifts evaluate identical terrain
// everywhere on the sphere to sub-millimeter precision (#108).
struct GpuCrustReliefParams {
    // x = kEast [rad/m], y = kNorth [rad/m], z = kUp [rad/m], w = reduced anchor phase [rad].
    std::array<std::array<float, 4>, kGpuCrustReliefModeCount> waveVectorAndPhase{};
    std::array<float, 4> amplitudes03{0.0f, 0.0f, 0.0f, 0.0f};
    std::array<float, 4> amplitudes47{0.0f, 0.0f, 0.0f, 0.0f};
};

} // namespace derivean::engine::gpu

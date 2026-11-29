#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <cstdint>

namespace derivean::render {

// Tracks bidirectional dive/emerge transition blur and instantaneous eye submergence depth.
struct UnderwaterState {
    float diveBlur{0.0f};
    float emergeBlur{0.0f};
    float eyeDepth{-10.0f};
    int waterMode{0}; // 0 = dry air, 1 = ocean 3D curved waterline, 2 = flat voxel pool
    bool wasSubmerged{false};
};

// Bit-aligned 1:1 match of GPU `evalOceanSurfaceY` and C++ `sampleWaveField` (Battjes & Janssen 1978, DREV-019).
double evalOceanSurfaceHeightCpu(const derivean::WaveFrame& waves, double worldX, double worldZ,
                                 double groundY, bool hasGround);

// Populates `WaveUniforms` and `UnderwaterUniforms` and advances dive/emerge blur state.
void updateWaterAndUnderwater(UnderwaterState& state, const derivean::Frame& frame,
                              const derivean::sim::WaterFlowGrid* flowGrid,
                              const CameraMatrices& cam, const SkyUniforms& sky,
                              float dt, uint32_t width, uint32_t height,
                              WaveUniforms& outWave, UnderwaterUniforms& outUw);

} // namespace derivean::render

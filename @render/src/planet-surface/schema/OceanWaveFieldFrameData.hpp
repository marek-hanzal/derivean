#pragma once

#include "column-hydrosphere/schema/OceanWaveGpuFieldSnapshot.hpp"
#include "planet-surface/schema/OceanWaveFieldUniforms.hpp"

namespace derivean::render::world {

// Combined CPU-synthesized 64x64 JONSWAP ocean wave tile snapshot and compact GPU uniform block for one rendered frame.
struct OceanWaveFieldFrameData {
    simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot snapshot{};
    OceanWaveFieldUniforms uniforms{};
};

} // namespace derivean::render::world

#pragma once

#include "voxel/type/Grid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean {

struct Frame;
struct Game;

struct LavaLightPatch {
    Position surface{};
    float radiusM{}, temperatureK{};
};

inline constexpr size_t PrimordialLightPatches = 65;

struct PrimordialLight {
    std::array<LavaLightPatch, PrimordialLightPatches> samples{};
    size_t count{};
    uint64_t epoch{};
    double x{}, z{};
    float localKelvin{};
    bool sampled{};
};

void projectPrimordialLight(Game& game, Frame& frame);

} // namespace derivean

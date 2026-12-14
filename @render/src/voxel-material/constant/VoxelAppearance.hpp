#pragma once
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-material/schema/VoxelComponentAppearance.hpp"

namespace derivean::render {
// The neutral row applies to materials without an authored optical profile. The profile only affects display.
inline constexpr VoxelComponentAppearance neutralVoxelAppearance{
    0, {{0.22f, 0.22f, 0.22f, 0.75f}, 0.12f, 0.5}, {{0.17f, 0.17f, 0.17f, 0.24f}, 0.38f, 0.5}};

// See docs/voxel-material.md for display choices and the two Fe emissivity anchors.
inline constexpr std::array voxelAppearances{VoxelComponentAppearance{simulation::thermodynamics::ironComponent,
                                                                      {{0.25f, 0.27f, 0.30f, 0.62f}, 0.25f, 0.35},
                                                                      {{0.19f, 0.21f, 0.24f, 0.18f}, 0.55f, 0.37}},
                                             VoxelComponentAppearance{simulation::thermodynamics::forsteriteComponent,
                                                                      {{0.25f, 0.30f, 0.15f, 0.83f}, 0.08f, 0.5},
                                                                      {{0.14f, 0.18f, 0.08f, 0.26f}, 0.32f, 0.5}}};
} // namespace derivean::render

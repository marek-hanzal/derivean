#pragma once
#include <array>

namespace derivean::render {
struct VoxelPhaseAppearance {
    std::array<float, 4> reflectanceAndRoughness;
    float gloss;
    double emissivity;
};
} // namespace derivean::render

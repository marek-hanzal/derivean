#pragma once

#include <array>

namespace derivean::render::world {

struct UnpackedSurfaceChunkMagmaCrustHeader {
    std::array<float, 4U> cornerBulkTemperaturesKelvin{};
    float cornerStepKelvin = 2.0f;
    bool valid = false;
};

} // namespace derivean::render::world

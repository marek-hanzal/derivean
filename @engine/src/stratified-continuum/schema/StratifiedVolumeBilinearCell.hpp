#pragma once

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Precomputed 2x2 column indices and bilinear weights for one local (east, north) coordinate on a
// StratifiedMatterVolume.
struct StratifiedVolumeBilinearCell {
    std::uint32_t eastZero = 0U;
    std::uint32_t eastOne = 0U;
    std::uint32_t northZero = 0U;
    std::uint32_t northOne = 0U;
    double weightZeroZero = 1.0;
    double weightOneZero = 0.0;
    double weightZeroOne = 0.0;
    double weightOneOne = 0.0;
};

} // namespace derivean::engine::stratifiedContinuum

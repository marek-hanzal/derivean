#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world::detail {

// Bilinear corner indices and weights on a regular square grid shared by Band B and Band C attribute interpolation.
struct BilinearGridStencil {
    std::size_t indexZeroZero = 0U;
    std::size_t indexOneZero = 0U;
    std::size_t indexZeroOne = 0U;
    std::size_t indexOneOne = 0U;
    float weightZeroZero = 1.0f;
    float weightOneZero = 0.0f;
    float weightZeroOne = 0.0f;
    float weightOneOne = 0.0f;

    [[nodiscard]] float blendScalar(float valueZeroZero, float valueOneZero, float valueZeroOne,
                                    float valueOneOne) const noexcept {
        return weightZeroZero * valueZeroZero + weightOneZero * valueOneZero + weightZeroOne * valueZeroOne +
               weightOneOne * valueOneOne;
    }
};

[[nodiscard]] inline BilinearGridStencil computeBilinearGridStencil(std::uint32_t gridSide, double originEastMeters,
                                                                    double originSouthMeters, double spacingMeters,
                                                                    double eastMeters, double southMeters,
                                                                    double centerOffsetCells) noexcept {
    const double maximumCoordinate = static_cast<double>(gridSide - 1U);
    const double scaledEast =
        std::clamp((eastMeters - originEastMeters) / spacingMeters - centerOffsetCells, 0.0, maximumCoordinate);
    const double scaledSouth =
        std::clamp((southMeters - originSouthMeters) / spacingMeters - centerOffsetCells, 0.0, maximumCoordinate);
    const auto eastZero = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(scaledEast)), gridSide - 2U);
    const auto southZero = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(scaledSouth)), gridSide - 2U);
    const float fractionEast = static_cast<float>(scaledEast - static_cast<double>(eastZero));
    const float fractionSouth = static_cast<float>(scaledSouth - static_cast<double>(southZero));
    const std::size_t rowZero = static_cast<std::size_t>(southZero) * gridSide;
    const std::size_t rowOne = static_cast<std::size_t>(southZero + 1U) * gridSide;
    return BilinearGridStencil{
        .indexZeroZero = rowZero + eastZero,
        .indexOneZero = rowZero + eastZero + 1U,
        .indexZeroOne = rowOne + eastZero,
        .indexOneOne = rowOne + eastZero + 1U,
        .weightZeroZero = (1.0f - fractionEast) * (1.0f - fractionSouth),
        .weightOneZero = fractionEast * (1.0f - fractionSouth),
        .weightZeroOne = (1.0f - fractionEast) * fractionSouth,
        .weightOneOne = fractionEast * fractionSouth,
    };
}

} // namespace derivean::render::world::detail

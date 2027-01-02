#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

namespace derivean::application::planetTour {

struct HighDynamicRangeBufferAudit {
    std::string bufferLabel{};
    std::string pixelFormatName{};
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::size_t totalPixelCount = 0U;
    std::size_t notANumberPixelCount = 0U;
    std::size_t infinityPixelCount = 0U;
    std::size_t negativeChannelPixelCount = 0U;
    std::size_t nonZeroPixelCount = 0U;
    double maximumFiniteRadiance = 0.0;
    double meanLuminance = 0.0;
    bool present = false;
    bool readbackSucceeded = false;

    [[nodiscard]] bool isZeroNotANumberAndInfinity() const noexcept {
        return readbackSucceeded && totalPixelCount > 0U && notANumberPixelCount == 0U && infinityPixelCount == 0U;
    }
};

} // namespace derivean::application::planetTour

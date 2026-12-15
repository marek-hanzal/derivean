#pragma once
#include <cstddef>

namespace derivean::render {
inline constexpr std::size_t flightBudgetBytes = 256 * 1024 * 1024;
inline constexpr std::size_t maximumFlightBuffers = 16384;
// D32 nearest crossing, RGBA8 winning native color and R32 surface provenance.
inline constexpr std::size_t flightAttachmentBytesPerPixel = 3 * sizeof(float);

[[nodiscard]] inline bool fitsFlightAttachments(unsigned width, unsigned height, std::size_t remainingBytes) {
    return width && height && width <= remainingBytes / flightAttachmentBytesPerPixel / height;
}
} // namespace derivean::render

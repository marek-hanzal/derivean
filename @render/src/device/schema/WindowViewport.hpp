#pragma once

#include <cstdint>

namespace derivean::render::device {

struct WindowViewport {
    int windowWidth;
    int windowHeight;
    std::uint32_t pixelWidth;
    std::uint32_t pixelHeight;
};

} // namespace derivean::render::device

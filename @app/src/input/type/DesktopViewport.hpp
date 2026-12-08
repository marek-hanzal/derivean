#pragma once

#include <cstdint>

namespace derivean::application::input {

struct DesktopViewport {
    int windowWidth;
    int windowHeight;
    std::uint32_t pixelWidth;
    std::uint32_t pixelHeight;
};

} // namespace derivean::application::input

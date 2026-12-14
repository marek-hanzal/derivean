#pragma once
#include "frame-capture/service/PresentedFrame.hpp"
#include "globe/fn/DrawGlobe.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include <array>
#include <stdexcept>

namespace derivean::application::test::globe {
using Color = std::array<int, 3>;
using Image = PresentedFrame::Surface;
using Graphics = render::device::GraphicsDevice;
using State = simulation::thermodynamics::ThermodynamicState;

inline void require(bool result, const std::string& reason) {
    if (!result) {
        throw std::runtime_error(reason);
    }
}

template <typename Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

[[nodiscard]] Image draw(Graphics& graphics, const render::OpaqueSurface& surface);
[[nodiscard]] Color pixel(const Image& image, int column, int row);
void comparePixel(const Image& image, int column, int row, Color expected);
void compareImages(const Image& first, const Image& second);
} // namespace derivean::application::test::globe

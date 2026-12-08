#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyRadiativePhaseBoundaryTransit(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

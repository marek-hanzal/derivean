#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyPlanetaryAtmosphereDynamics384(const render::device::GraphicsDevice& graphicsDevice);
bool verifyFastPlanetaryAtmosphereDynamics384(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

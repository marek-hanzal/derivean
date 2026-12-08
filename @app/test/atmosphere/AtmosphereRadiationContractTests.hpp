#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyPlanetaryAtmosphereRadiation383(const render::device::GraphicsDevice& graphicsDevice);
bool verifyFastPlanetaryAtmosphereClosure383(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

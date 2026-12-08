#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyResetCancelsLanding(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

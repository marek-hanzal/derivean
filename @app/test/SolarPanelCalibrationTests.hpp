#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifySolarPanelCalibration(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifySurfaceReadbackRetry(const render::device::GraphicsDevice& graphicsDevice);
bool verifySurfaceEditReadbackRetry(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

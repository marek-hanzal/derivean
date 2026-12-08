#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyDepthTargetResize(render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

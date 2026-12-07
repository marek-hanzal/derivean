#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyShiftHistoryFrameRollback(const render::device::GraphicsDevice& graphicsDevice);

}

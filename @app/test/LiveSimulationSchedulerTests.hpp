#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test {

bool verifyLiveSimulationScheduler();
bool verifyLiveSchedulerResetRetry(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::clock::scheduling {

bool verifyDesktopSchedulerRollback(const render::device::GraphicsDevice& graphicsDevice);

}

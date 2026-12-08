#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyResetGroundProbeRetry(const render::device::GraphicsDevice& graphicsDevice);

}

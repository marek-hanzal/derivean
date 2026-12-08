#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyDepartureCapturePartialOverwrite(const render::device::GraphicsDevice& graphicsDevice);

}

#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyUninitializedLandingRollback(const render::device::GraphicsDevice& graphicsDevice);

}

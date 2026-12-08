#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::persistence {

bool verifyPostStepFlightReplay(const render::device::GraphicsDevice& graphicsDevice);

}

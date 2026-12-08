#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::clock::replay {

bool verifyGeologicalClockLiveResumeAndReplay132(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::clock::replay

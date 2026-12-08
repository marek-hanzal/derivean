#pragma once

#include "surface/replay/type/ReplayRedirectTiming.hpp"

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyQueuedRedirectTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayRedirectTiming& timing);

}

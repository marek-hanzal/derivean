#pragma once

#include "surface/replay/type/ReplayDetourTiming.hpp"

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyDetourReplayTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayDetourTiming& shortDetour, ReplayDetourTiming& longDetour);

}

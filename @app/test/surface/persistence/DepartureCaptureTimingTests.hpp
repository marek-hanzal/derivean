#pragma once

#include "surface/persistence/type/ReplayShiftTiming.hpp"

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyDepartureCaptureTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayShiftTiming& timing);

}

#pragma once
#include "device/service/GraphicsDevice.hpp"
#include "input/service/DesktopEventQueue.hpp"

namespace derivean::application::test {
[[nodiscard]] bool verifyPlanetDesktop(render::device::GraphicsDevice& graphics,
                                       const input::DesktopEventQueue& events);
} // namespace derivean::application::test

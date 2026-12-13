#pragma once

#include "device/service/GraphicsDevice.hpp"

namespace derivean::application::test {

bool verifyDesktop(render::device::GraphicsDevice& graphicsDevice);
bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test

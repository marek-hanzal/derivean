#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application {

[[nodiscard]] bool drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                               PresentedFrame* capture);

}

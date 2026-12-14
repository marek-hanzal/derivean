#pragma once

#include "desktop/schema/DesktopFrameResult.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application {
struct DesktopScene;

[[nodiscard]] DesktopFrameResult drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                                             PresentedFrame* capture, DesktopScene* scene = nullptr);

} // namespace derivean::application

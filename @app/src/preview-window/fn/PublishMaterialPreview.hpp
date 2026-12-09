#pragma once

#include "preview-window/schema/PreviewWindow.hpp"

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] bool publishMaterialPreview(DiagnosticHud& inspector, Preview preview, double elapsedSeconds);

} // namespace derivean::application::ui

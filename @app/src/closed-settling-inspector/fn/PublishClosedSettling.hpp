#pragma once

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] bool publishClosedSettling(DiagnosticHud& inspector, double elapsedSeconds);

} // namespace derivean::application::ui

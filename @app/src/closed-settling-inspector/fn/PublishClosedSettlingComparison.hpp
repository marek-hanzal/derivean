#pragma once

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] bool publishClosedSettlingComparison(DiagnosticHud& inspector, double elapsedSeconds);

} // namespace derivean::application::ui

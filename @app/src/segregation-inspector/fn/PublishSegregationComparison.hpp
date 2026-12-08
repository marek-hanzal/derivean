#pragma once

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] bool publishSegregationComparison(DiagnosticHud& inspector, double elapsedSeconds);

} // namespace derivean::application::ui

#pragma once

#include <optional>

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] std::optional<double> publishSettledCooling(DiagnosticHud& inspector, double elapsedSeconds);

} // namespace derivean::application::ui

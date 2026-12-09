#pragma once

#include <optional>

namespace derivean::application::ui {

class DiagnosticHud;

// Publishes the reference mixture and returns the actual heat withdrawn from it.
[[nodiscard]] std::optional<double> publishMixtureCooling(DiagnosticHud& inspector, double heatRequestedJoules);

} // namespace derivean::application::ui

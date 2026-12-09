#pragma once

namespace derivean::application::ui {

class DiagnosticHud;

[[nodiscard]] bool publishSettlingInterfaceCooling(DiagnosticHud& inspector, double elapsedSeconds);

} // namespace derivean::application::ui

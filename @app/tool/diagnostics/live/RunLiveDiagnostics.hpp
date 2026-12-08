#pragma once

#include "diagnostics/option/DiagnosticsOptions.hpp"

namespace derivean::application::tool {

bool runLiveDiagnostics(
    const render::device::GraphicsDevice& graphicsDevice,
    const DiagnosticsOptions& options
);

} // namespace derivean::application::tool

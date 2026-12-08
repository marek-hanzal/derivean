#pragma once

#include "diagnostics/live/LiveDiagnosticsStats.hpp"
#include "diagnostics/option/DiagnosticsOptions.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::tool {

bool printLiveDiagnosticReport(
    const render::device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    const DiagnosticsOptions& options,
    const LiveDiagnosticsStats& timing
);

} // namespace derivean::application::tool

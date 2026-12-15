#pragma once

#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowResult.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::surfaceFlow {

// Unified semi-implicit Casulli (1990) + Huppert (1982) finite-volume viscous free-surface solver
// over an abstract cell-and-edge graph. Operates identically in Day Time (0.01-0.1 s propagating
// gravity waves, shoaling, solidifying ridges) and Deep Time (1 Myr viscous gravity currents and
// hydrostatic equipotential basin leveling) using strictly data-driven equation-of-state parameters.
// See docs/credits.md#unified-viscous-surface-flow-v6.
[[nodiscard]] std::expected<SurfaceFlowLedger, std::string> evolveSurfaceFlow(
    const SurfaceFlowGraph& graph, SurfaceFlowState& state, double stepDurationSeconds,
    const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Convenience overload allocating a temporary workspace for one-off or test invocations.
[[nodiscard]] std::expected<SurfaceFlowLedger, std::string> evolveSurfaceFlow(
    const SurfaceFlowGraph& graph, SurfaceFlowState& state, double stepDurationSeconds,
    const SurfaceFlowConfiguration& configuration = {}, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

// Extended entry point returning exact paired edge volume fluxes and viscous dissipation energies
// alongside the ledger for conservative multi-species global planetary coupling.
[[nodiscard]] std::expected<SurfaceFlowStepSummary, std::string> evolveSurfaceFlowWithFluxes(
    const SurfaceFlowGraph& graph, SurfaceFlowState& state, double stepDurationSeconds,
    const SurfaceFlowConfiguration& configuration, SurfaceFlowWorkspace& workspace, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::surfaceFlow

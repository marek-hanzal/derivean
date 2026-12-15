#pragma once

#include "surface-flow/schema/SurfaceFlowLedger.hpp"

#include <span>

namespace derivean::simulation::surfaceFlow {

// Combines an ordered sequence of contiguous substep ledgers into one full-interval ledger using
// compensated summation while retaining worst-case per-substep volume and mass residuals so opposing
// substep errors can never cancel silently.
[[nodiscard]] SurfaceFlowLedger combineSurfaceFlowLedgers(std::span<const SurfaceFlowLedger> substepLedgers) noexcept;

// Appends a subsequent interval ledger onto an existing cumulative ledger without losing prior substeps.
void appendSurfaceFlowLedger(SurfaceFlowLedger& cumulativeLedger, const SurfaceFlowLedger& intervalLedger) noexcept;

} // namespace derivean::simulation::surfaceFlow

#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"

namespace derivean::engine::surfaceFlowPatch {

// 128-byte Apple Silicon cache-line-aligned per-strip ledger accumulator eliminating cross-core false sharing
// across parallel WorkQueue::runBatch strips.
struct alignas(concurrency::cacheLineAlignmentBytes) StripThermalLedgerAccumulators {
    double finalMobileVolumeCubicMeters = 0.0;
    double finalTotalVolumeCubicMeters = 0.0;
    double outerBoundaryVolumeCubicMeters = 0.0;
    double viscousHeatingJoules = 0.0;
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch

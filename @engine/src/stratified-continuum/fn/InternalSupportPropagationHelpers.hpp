#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedSpanStressSummary.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

void propagateDirectionalSupportMetrics(const StratifiedMatterVolume& volume, core::WorkQueue* workQueue,
                                        std::vector<StratifiedSpanStressSummary>& summaries,
                                        std::vector<double>& minimumConnectedSoffitEastOut,
                                        std::vector<double>& minimumConnectedSoffitNorthOut,
                                        std::vector<double>& cantileverMaximumTipDistanceOut);

[[nodiscard]] std::vector<double> propagateArchingLoadToGroundedPillars(
    const StratifiedMatterVolume& volume, const std::vector<StratifiedSpanStressSummary>& summaries,
    double gravityMetersPerSecondSquared, core::WorkQueue* workQueue);

} // namespace derivean::engine::stratifiedContinuum::detail

#pragma once

#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedSpanStressSummary.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum::detail {

void propagateDirectionalSupportMetrics(const StratifiedMatterVolume& volume, core::WorkQueue* workQueue,
                                        std::vector<StratifiedSpanStressSummary>& summaries,
                                        StratifiedContinuumStepWorkspace& workspace);

void propagateArchingLoadToGroundedPillars(const StratifiedMatterVolume& volume,
                                           const std::vector<StratifiedSpanStressSummary>& summaries,
                                           double gravityMetersPerSecondSquared, core::WorkQueue* workQueue,
                                           StratifiedContinuumStepWorkspace& workspace);

} // namespace derivean::engine::stratifiedContinuum::detail

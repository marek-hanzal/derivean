#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepOutcome.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Deterministically replays all missed canonical DayTime physical quanta for one resident
// StratifiedMatterVolumeTile from its lastAdvancedQuantumIndex up to targetQuantumIndex, committing
// the resulting volume or clean timestamp atomically into tileCache so tile state is route-independent.
[[nodiscard]] bool catchUpStratifiedTileToQuantum(
    stratifiedContinuum::StratifiedMatterVolumeTileCache& tileCache,
    const std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>& tileSnapshot,
    const surfaceExplorer::SurfaceRelief* relief, StratifiedDaytimeSessionState& sessionState,
    std::uint64_t targetQuantumIndex, core::WorkQueue* workQueue, LiveStratifiedDaytimeStepOutcome& aggregateOutcome);

} // namespace derivean::engine::stratifiedDaytimeCoupling

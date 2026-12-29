#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"
#include "stratified-daytime-coupling/schema/RecordedDaytimeQuantumEntry.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

void recordBolideCratersForQuantum(StratifiedDaytimeSessionState& sessionState,
                                   const surfaceBolides::LiveBolideCraterLedger* craterLedger,
                                   std::uint64_t quantumIndex);

void appendIdempotentRecordedBolideExcavationsForTile(const stratifiedContinuum::StratifiedMatterVolumeTile& tile,
                                                      std::uint64_t quantumIndex,
                                                      const StratifiedDaytimeSessionState& sessionState,
                                                      const TileEventApplicationOverlay* localOverlay,
                                                      StratifiedDaytimeStepParameters& parameters,
                                                      PendingTileEventApplications& pendingApplicationsOut);

void appendIdempotentRecordedSeismicForcingForTile(const stratifiedContinuum::StratifiedMatterVolumeTile& tile,
                                                   const RecordedDaytimeQuantumEntry& recordedQuantum,
                                                   const StratifiedDaytimeSessionState& sessionState,
                                                   const TileEventApplicationOverlay* localOverlay,
                                                   StratifiedDaytimeStepParameters& parameters,
                                                   PendingTileEventApplications& pendingApplicationsOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail

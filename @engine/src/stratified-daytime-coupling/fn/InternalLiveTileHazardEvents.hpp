#pragma once

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

void appendIdempotentBolideExcavationsForTile(const stratifiedContinuum::StratifiedMatterVolumeTile& tile,
                                              const surfaceBolides::LiveBolideCraterLedger* craterLedger,
                                              const StratifiedDaytimeSessionState& sessionState,
                                              StratifiedDaytimeStepParameters& parameters,
                                              PendingTileEventApplications& pendingApplicationsOut);

void appendIdempotentSeismicForcingForTile(const stratifiedContinuum::StratifiedMatterVolumeTile& tile,
                                           const seismicMechanics::LiveSeismicSystem* liveSeismicSystem,
                                           const StratifiedDaytimeSessionState& sessionState,
                                           StratifiedDaytimeStepParameters& parameters,
                                           PendingTileEventApplications& pendingApplicationsOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail

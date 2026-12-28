#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepInputs.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "stratified-daytime-coupling/schema/StratifiedEventTileApplicationKey.hpp"

#include <utility>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct PendingTileEventApplications {
    std::vector<StratifiedEventTileApplicationKey> bolideCraterKeys{};
    std::vector<std::pair<StratifiedEventTileApplicationKey, double>> seismicWavePeakAccelerations{};
};

[[nodiscard]] StratifiedDaytimeStepParameters buildLiveTileDaytimeStepParameters(
    const stratifiedContinuum::StratifiedMatterVolumeTile& tile, const LiveStratifiedDaytimeStepInputs& inputs,
    const StratifiedDaytimeSessionState& sessionState, bool hasCoupledSurfaceFlow,
    PendingTileEventApplications& pendingApplicationsOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail

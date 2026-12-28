#pragma once

#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepInputs.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepOutcome.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Production DayTime session driver coupling near-field StratifiedMatterVolumeTile instances with
// live LocalSurfaceFlowPatch hydrodynamics, planetary precipitation and wind shear, live bolide craters,
// and live seismic waves with per-(event, tile) idempotence and partition-of-unity overlap conservation.
[[nodiscard]] LiveStratifiedDaytimeStepOutcome advanceLiveStratifiedDaytimeSession(
    StratifiedDaytimeSessionState& sessionState, const LiveStratifiedDaytimeStepInputs& inputs);

} // namespace derivean::engine::stratifiedDaytimeCoupling

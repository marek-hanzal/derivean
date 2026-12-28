#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepReport.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Advances one coupled DayTime physical step across StratifiedMatterVolume and an optional
// overlapping surface-flow grid, enforcing exact substage and full-interval constituent mass
// conservation with atomic rollback on violation, bitwise 1T == NT determinism, and selective
// dirty-brick / Jolt collision invalidation bounds.
[[nodiscard]] StratifiedDaytimeStepReport advanceStratifiedDaytimeCouplingStep(
    stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, CoupledSurfaceFlowTarget* surfaceFlowTarget,
    const StratifiedDaytimeStepParameters& parameters);

} // namespace derivean::engine::stratifiedDaytimeCoupling

#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiTileSurfaceFlowPartition.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepOutcome.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling {

// Advances a deterministically ordered set of active overlapping StratifiedMatterVolumeTile instances
// coupled to an optional live LocalSurfaceFlowPatch using exact partition-of-unity SWE cell fluid and
// solute splitting (eliminating overlap-apron double counting to <= 1e-12 relative mass error) and
// commits only tiles with non-empty localized dirty bounds into StratifiedMatterVolumeTileCache.
[[nodiscard]] LiveStratifiedDaytimeStepOutcome coupleOverlappingStratifiedTilesWithSurfaceFlow(
    stratifiedContinuum::StratifiedMatterVolumeTileCache& tileCache,
    std::span<const std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>> orderedTiles,
    std::span<const StratifiedDaytimeStepParameters> perTileParameters,
    surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>*
        surfaceFlowDissolvedSolutes,
    double stepDeltaSeconds, bool advanceSurfaceFlowHydrodynamics, std::uint32_t surfaceFlowSubstepCount,
    core::WorkQueue* workQueue, std::vector<std::uint8_t>* tileStepAcceptedFlagsOut = nullptr,
    std::optional<std::uint64_t> committedQuantumIndex = std::nullopt,
    std::optional<double> committedPhysicalSeconds = std::nullopt,
    const detail::MultiTileSurfaceFlowPartition* prebuiltPartition = nullptr);

} // namespace derivean::engine::stratifiedDaytimeCoupling

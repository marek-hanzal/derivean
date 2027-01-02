#pragma once

#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum::detail {

void emitLateralWallTalusToExposedNeighbors(
    std::size_t columnIndex, const StratifiedColumnSpan& span, const StratifiedMatterVolume& volume,
    double removedSolid, double removedFluid,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& removedSolutes,
    std::array<DirectionalLateralTalusDrop, 4U>& emittedLateralDropsOut, double& fallbackExportSolidInOut,
    double& fallbackExportFluidInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& fallbackExportSolutesInOut) noexcept;

void gatherAndCanonicalizeLateralTalus(
    const StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog, core::WorkQueue* workQueue,
    const std::vector<std::array<DirectionalLateralTalusDrop, 4U>>& emittedLateralDrops,
    const StratifiedColumnSpanArena& inputChunkedSpans, StratifiedColumnSpanArena& outputChunkedSpans,
    std::vector<StratifiedVolumeBoundaryFluxes>& chunkFluxes, std::vector<std::uint8_t>& chunkMutatedFlags);

} // namespace derivean::engine::stratifiedContinuum::detail

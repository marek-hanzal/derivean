#pragma once

#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum {
extern template struct FlatChunkedColumnArena<StratifiedColumnSpan>;
} // namespace derivean::engine::stratifiedContinuum

namespace derivean::engine::stratifiedContinuum::detail {

inline constexpr std::size_t deterministicFluxReductionChunkColumns = deterministicChunkColumns;

[[nodiscard]] inline std::size_t computeFluxReductionChunkCount(std::size_t columnCount) noexcept {
    return computeDeterministicColumnChunkCount(columnCount);
}

// Reusable thread-local scratch buffers eliminating per-substep and per-tile heap churn across
// percolation, reactive mineral transfer, stress-arching, weathering/collapse, and compilation.
struct StratifiedContinuumStepWorkspace {
    // Percolation substep scratch.
    std::vector<PreparedSpanHydraulics> hydraulics{};
    std::vector<std::uint32_t> acceptedCarrierRowForSpan{};
    std::vector<double> donorScaleFactors{};
    std::vector<double> receiverScaleFactors{};
    std::vector<StratifiedColumnSpan> nextSpans{};

    // Stress field & arching propagation scratch.
    std::vector<double> directOverburdenPascals{};
    std::vector<double> unsupportedStackBottomMeters{};
    std::vector<double> unsupportedStackTopMeters{};
    std::vector<double> unsupportedStackTotalMassPerArea{};
    std::vector<std::uint64_t> chunkUnsupportedSpanCounts{};
    std::vector<double> minimumSoffitEastMeters{};
    std::vector<double> minimumSoffitNorthMeters{};
    std::vector<double> cantileverLengthMeters{};
    std::vector<double> pillarTransferredLoadPascals{};
    std::array<std::vector<double>, 4U> directionalDistances{};
    std::array<std::vector<double>, 4U> nextDirectionalDistances{};
    std::array<std::vector<double>, 4U> cantileverTipDistances{};
    std::array<std::vector<double>, 4U> nextCantileverTipDistances{};
    std::vector<double> nextSoffitEastMeters{};
    std::vector<double> nextSoffitNorthMeters{};
    std::vector<double> minimumDistanceToSupport{};
    std::vector<double> activeFlowLoadPascals{};
    std::vector<double> nextFlowLoadPascals{};
    std::vector<std::uint32_t> horizontalDownhillCount{};

    // Compact 256-column chunked CSR staging & deterministic reductions.
    FlatChunkedColumnArena<StratifiedColumnSpan> chunkedSpansArena{};
    FlatChunkedColumnArena<StratifiedColumnSpan> secondaryChunkedSpansArena{};
    std::vector<std::array<DirectionalLateralTalusDrop, 4U>> emittedLateralDrops{};
    std::vector<StratifiedVolumeBoundaryFluxes> chunkBoundaryFluxes{};
    std::vector<StratifiedInternalPhaseTransfers> chunkPhaseTransfers{};
    std::vector<std::uint64_t> chunkEventCounts{};
    std::vector<std::uint8_t> chunkMutatedFlags{};
};

[[nodiscard]] inline StratifiedContinuumStepWorkspace& acquireStratifiedContinuumStepWorkspace() {
    thread_local StratifiedContinuumStepWorkspace workspace{};
    return workspace;
}

} // namespace derivean::engine::stratifiedContinuum::detail

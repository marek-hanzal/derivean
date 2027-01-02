#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/CoupledDomainSeamAndLedgerReduction.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/schema/ArenaStagedSeamFluxBatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <unordered_set>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::frameArena;
using namespace derivean::engine::surfaceFlowPatch;

[[nodiscard]] bool checkWavefrontExpansionArenaGrowthCheckpointSafety() {
    constexpr double earthRadiusMeters = 6'371'000.0;
    constexpr std::uint32_t gridSideCells = 2U;
    constexpr double cellSpacingMeters = 64.0;
    const auto sharedGraph = std::make_shared<simulation::surfaceFlow::SurfaceFlowGraph>();

    PersistentSurfaceFlowStore store{};
    store.sourceRunIdentity = 1U;
    store.sourceMatterRevision = 1U;
    store.maximumCachedActiveTiles = 32U;

    std::unordered_set<const LocalSurfaceFlowPatch*> expectedTilePointers;
    const auto insertWetTile = [&](std::int64_t horizontalIndex, std::int64_t verticalIndex) {
        const WorldSurfaceFlowTileKey key{
            .sourceRunIdentity = 1U,
            .sourceMatterRevision = 1U,
            .cubeFaceIndex = 0U,
            .tileHorizontalIndex = horizontalIndex,
            .tileVerticalIndex = verticalIndex,
        };
        auto& entry = store.tiles[key];
        auto& patch = entry.patch;
        patch.tileKey = key;
        patch.gridSideCells = gridSideCells;
        patch.cellSpacingMeters = cellSpacingMeters;
        patch.planetRadiusMeters = earthRadiusMeters;
        patch.usesCubeFaceLattice = true;
        patch.hasActiveMobileFlow = true;
        patch.hasExternalPhysicalInput = true;
        patch.sharedGraph = sharedGraph;
        patch.state.cells.assign(static_cast<std::size_t>(gridSideCells) * gridSideCells,
                                 simulation::surfaceFlow::SurfaceFlowCellState{
                                     .bedElevationMeters = 0.0,
                                     .mobileDepthMeters = 2.0,
                                     .temperatureKelvin = 290.0,
                                     .densityKilogramsPerCubicMeter = 1000.0,
                                     .liquidMassFraction = 1.0,
                                 });
        expectedTilePointers.insert(&patch);
    };

    // Populate 3 adjacent canonical 3x3 domains (27 tiles total: horizontal [-4..4], vertical [-1..1]).
    for (std::int64_t verticalIndex = -1; verticalIndex <= 1; ++verticalIndex) {
        for (std::int64_t horizontalIndex = -4; horizontalIndex <= 4; ++horizontalIndex) {
            insertWetTile(horizontalIndex, verticalIndex);
        }
    }

    LinearBumpArena& scratchArena = acquireCurrentThreadScratchArena();
    const std::uint64_t overflowBefore = scratchArena.statistics().overflowFallbackCount;
    const ScopedFrameArenaCheckpoint outerCheckpoint{scratchArena};
    auto coupledGroup = makeArenaVector<LocalSurfaceFlowPatch*>(scratchArena, 18U);
    for (std::int64_t verticalIndex = -1; verticalIndex <= 1; ++verticalIndex) {
        for (std::int64_t horizontalIndex = -1; horizontalIndex <= 1; ++horizontalIndex) {
            const WorldSurfaceFlowTileKey key{
                .sourceRunIdentity = 1U,
                .sourceMatterRevision = 1U,
                .cubeFaceIndex = 0U,
                .tileHorizontalIndex = horizontalIndex,
                .tileVerticalIndex = verticalIndex,
            };
            coupledGroup.push_back(&store.tiles.at(key).patch);
        }
    }

    // Expanding from 9 tiles to 27 tiles forces ArenaVector reallocation beyond initial capacity (18).
    expandCoupledWavefrontGroupInArena(store, coupledGroup, nullptr);

    // Immediately overwrite subsequent scratch arena bytes to catch any invalid inner checkpoint rewind.
    auto poisonScratch = makeFilledArenaVector<std::uint64_t>(scratchArena, 512U, 0xCAFEBABE87654321ULL);
    if (poisonScratch.empty() || poisonScratch[0U] != 0xCAFEBABE87654321ULL) {
        std::fprintf(stderr, "[FAIL] frameArena: scratch poison allocation failed\n");
        return false;
    }

    if (coupledGroup.size() != 27U || !scratchArena.ownsPointer(static_cast<const void*>(coupledGroup.data())) ||
        scratchArena.statistics().overflowFallbackCount != overflowBefore) {
        std::fprintf(stderr, "[FAIL] frameArena: wavefront arena expansion failed or overflowed (size=%zu)\n",
                     coupledGroup.size());
        return false;
    }
    for (const LocalSurfaceFlowPatch* tilePointer : coupledGroup) {
        if (!expectedTilePointers.contains(tilePointer)) {
            std::fprintf(stderr, "[FAIL] frameArena: wavefront expansion left corrupted tile pointer after rewind\n");
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkCoupledSeamFluxBatchCheckpointSafety() {
    CoupledSurfaceFlowDomainLayout layout{};
    layout.gridSideCells = 2U;
    layout.cellsPerTile = 4U;
    layout.internalEdgesPerTile = 4U;
    layout.seamBindings.push_back(CoupledSurfaceFlowSeamBinding{
        .descriptor =
            WorldSurfaceFlowSeamDescriptor{
                .seamKey =
                    WorldSurfaceFlowSeamKey{
                        .firstTileKey =
                            WorldSurfaceFlowTileKey{
                                .sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 0U,
                                .tileHorizontalIndex = 0,
                                .tileVerticalIndex = 0,
                            },
                        .secondTileKey =
                            WorldSurfaceFlowTileKey{
                                .sourceRunIdentity = 1U,
                                .sourceMatterRevision = 1U,
                                .cubeFaceIndex = 0U,
                                .tileHorizontalIndex = 1,
                                .tileVerticalIndex = 0,
                            },
                    },
            },
        .firstTileIndex = 0U,
        .secondTileIndex = 1U,
        .edgeOffset = 0U,
        .edgeCount = 2U,
    });

    simulation::surfaceFlow::SurfaceFlowGraph coupledGraph{};
    coupledGraph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{.firstCellIndex = 0U, .secondCellIndex = 4U});
    coupledGraph.edges.push_back(simulation::surfaceFlow::SurfaceFlowEdge{.firstCellIndex = 1U, .secondCellIndex = 5U});

    simulation::surfaceFlow::SurfaceFlowState coupledState{};
    coupledState.edgeUnitDischargesSquareMetersPerSecond = {0.5, -0.25};

    PreStepThermalSkinSnapshot preStepSnapshot{};
    preStepSnapshot.densitiesKilogramsPerCubicMeter.assign(8U, 1000.0);
    preStepSnapshot.edgeTransferredSkinEnergiesJoules = {12.0, -6.0};

    simulation::surfaceFlow::SurfaceFlowWorkspace workspace{};
    workspace.edgeVolumeFluxesCubicMeters = {1.5, -0.75};
    workspace.initialSpecificEnergiesJoulesPerKilogram.assign(8U, 4200.0 * 290.0);

    LinearBumpArena& scratchArena = acquireCurrentThreadScratchArena();
    const std::uint64_t overflowBefore = scratchArena.statistics().overflowFallbackCount;
    const ScopedFrameArenaCheckpoint outerCheckpoint{scratchArena};
    // Intentionally pass an unreserved batch backed by scratchArena to prove callee pre-reserves before checkpoints.
    ArenaStagedSeamFluxBatch seamBatch{scratchArena};
    std::array<double, 2U> tileBoundaryVolumes{};
    std::array<double, 2U> tileMaximumDischarges{};

    collectCoupledDomainSeamFluxRecords(layout, coupledGraph, coupledState, preStepSnapshot, workspace, 2U, 7U, true,
                                        tileBoundaryVolumes, tileMaximumDischarges, &seamBatch);

    // Overwrite freshly released scratch bytes immediately after return to detect any use-after-rewind.
    auto poisonScratch = makeFilledArenaVector<std::uint64_t>(scratchArena, 512U, 0xDEADBEEF12345678ULL);
    if (poisonScratch.empty() || poisonScratch[511U] != 0xDEADBEEF12345678ULL) {
        std::fprintf(stderr, "[FAIL] frameArena: seam batch scratch poison allocation failed\n");
        return false;
    }

    if (seamBatch.entries.size() != 1U || seamBatch.entries[0U].isExplicitZero ||
        seamBatch.payloadDoubles.size() != 8U || !scratchArena.ownsPointer(seamBatch.entries.data()) ||
        !scratchArena.ownsPointer(seamBatch.payloadDoubles.data()) ||
        scratchArena.statistics().overflowFallbackCount != overflowBefore) {
        std::fprintf(stderr, "[FAIL] frameArena: unreserved seam flux batch corrupted or overflowed\n");
        return false;
    }
    const SurfaceFlowSeamFluxView fluxView = seamBatch.buildFluxView(seamBatch.entries[0U]);
    if (fluxView.edgeVolumeFluxesCubicMeters.size() != 2U ||
        std::abs(fluxView.edgeVolumeFluxesCubicMeters[0U] - 1.5) > 1.0e-12 ||
        std::abs(fluxView.edgeVolumeFluxesCubicMeters[1U] + 0.75) > 1.0e-12 ||
        std::abs(fluxView.edgeSkinEnthalpyFluxesJoules[0U] - 12.0) > 1.0e-12 ||
        std::abs(tileBoundaryVolumes[0U] + 0.75) > 1.0e-12 || std::abs(tileBoundaryVolumes[1U] - 0.75) > 1.0e-12) {
        std::fprintf(stderr, "[FAIL] frameArena: seam flux batch payload altered after inner checkpoint rewind\n");
        return false;
    }
    return true;
}

} // namespace

bool checkFrameArenaCheckpointOrderRegressions() {
    return checkWavefrontExpansionArenaGrowthCheckpointSafety() && checkCoupledSeamFluxBatchCheckpointSafety();
}

} // namespace derivean::engine::test

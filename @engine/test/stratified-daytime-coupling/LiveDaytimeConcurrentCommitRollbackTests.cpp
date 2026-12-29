#include "stratified-daytime-coupling/DaytimeCouplingTestFixtures.hpp"
#include "stratified-daytime-coupling/StratifiedDaytimeCouplingTests.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/CoupleOverlappingStratifiedTilesWithSurfaceFlow.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::stratifiedDaytimeCoupling;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;
using namespace derivean::engine::test::daytimeCouplingFixture;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] double computeTotalPatchFluidMassKilograms(const LocalSurfaceFlowPatch& patch) noexcept {
    world::CompensatedSum massSum{};
    for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
        const auto& cell = patch.state.cells[cellIndex];
        world::accumulate(massSum, std::max(0.0, cell.mobileDepthMeters) *
                                       patch.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                       std::max(cell.densityKilogramsPerCubicMeter, 1.0));
    }
    return world::combined(massSum);
}

[[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> buildConcurrentCommitTestTile(
    const StratifiedMatterVolumeTileKey& tileKey, const SurfaceExplorer& explorer, double radiusMeters,
    const StratifiedContinuumMaterialCatalog& catalog, float initialCementationFraction) {
    constexpr std::uint32_t sideColumns = 16U;
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    std::vector<std::vector<StratifiedColumnSpan>> columns(static_cast<std::size_t>(sideColumns) * sideColumns);
    for (std::uint32_t northIndex = 0U; northIndex < sideColumns; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < sideColumns; ++eastIndex) {
            const std::size_t columnIndex = static_cast<std::size_t>(northIndex) * sideColumns + eastIndex;
            columns[columnIndex] = {
                makeStratifiedColumnSpan(0.0, 2.0, coarseSiliciclasticEndMemberSolidRowIndex, 0.30,
                                         static_cast<double>(initialCementationFraction), 0.0, 293.15,
                                         aqueousCarrierFluidRowIndex, 0.05, zeroSolutes, catalog),
            };
        }
    }
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(sideColumns, sideColumns, 1.0, -8.0, -8.0, 0.0,
                                                                         std::move(columns), catalog);
    return buildExplicitStratifiedMatterVolumeTile(tileKey, explorer.up, explorer.east, -explorer.south, radiusMeters,
                                                   2.0, catalog, std::move(volume));
}

[[nodiscard]] bool verifyAtomicSnapshotCommitAndPointerIdentity() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const StratifiedMatterVolumeTileKey tileKey{explicitStratifiedTileCubeFaceIndex, 410U, 410U};

    StratifiedMatterVolumeTileCache cache{8U};
    cache.registerMutableTile(buildConcurrentCommitTestTile(tileKey, explorer, testEarthRadiusMeters, catalog, 0.40F));
    const auto staleSnapshot = cache.findResidentTileCoveringDirection(explorer.up);
    if (!staleSnapshot || staleSnapshot->volume.spans.empty()) {
        return false;
    }

    StratifiedMatterVolume firstCandidateVolume = staleSnapshot->volume;
    const std::size_t expectedCandidateSpanCount = firstCandidateVolume.spans.size();
    const float concurrentCementationMarker = 0.875F;
    const bool concurrentBumpApplied = cache.mutateResidentTile(tileKey, [&](StratifiedMatterVolumeTile& mutableTile) {
        mutableTile.volume.spans[0U].cementationFraction = concurrentCementationMarker;
    });
    StratifiedTileDirtyBounds fullDirtyBounds{.hasVisualOrCollisionChange = true, .fullTileDirty = true};
    const bool staleCommitSucceeded = cache.tryCommitSteppedVolumeFromSnapshot(
        tileKey, staleSnapshot.get(), std::move(firstCandidateVolume), fullDirtyBounds);
    const auto residentAfterConflict = cache.findResidentTileCoveringDirection(explorer.up);
    if (!concurrentBumpApplied || staleCommitSucceeded || !residentAfterConflict ||
        residentAfterConflict->volume.spans.size() != expectedCandidateSpanCount ||
        std::abs(residentAfterConflict->volume.spans[0U].cementationFraction - concurrentCementationMarker) > 1.0e-6F) {
        std::printf("stratifiedDaytimeCoupling FAIL: snapshot commit conflict handling failed\n");
        return false;
    }

    // Re-registering a distinct tile instance with the same tileRevision must still fail pointer-identity comparison.
    auto replacedSameRevisionTile =
        buildConcurrentCommitTestTile(tileKey, explorer, testEarthRadiusMeters, catalog, 0.625F);
    replacedSameRevisionTile->tileRevision = residentAfterConflict->tileRevision;
    cache.registerMutableTile(replacedSameRevisionTile);
    StratifiedMatterVolume secondCandidateVolume = residentAfterConflict->volume;
    const bool sameRevisionReplacementCommitted = cache.tryCommitSteppedVolumeFromSnapshot(
        tileKey, residentAfterConflict.get(), std::move(secondCandidateVolume), fullDirtyBounds);
    const auto residentAfterReplacement = cache.findResidentTileCoveringDirection(explorer.up);
    if (sameRevisionReplacementCommitted || !residentAfterReplacement ||
        residentAfterReplacement->volume.spans.size() != expectedCandidateSpanCount ||
        std::abs(residentAfterReplacement->volume.spans[0U].cementationFraction - 0.625F) > 1.0e-6F) {
        std::printf("stratifiedDaytimeCoupling FAIL: pointer identity check failed for matching revision\n");
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyCoupledSurfaceFlowRollbackOnConcurrentTileMutation() {
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const StratifiedMatterVolumeTileKey tileKey{explicitStratifiedTileCubeFaceIndex, 411U, 411U};

    StratifiedMatterVolumeTileCache cache{8U};
    cache.registerMutableTile(buildConcurrentCommitTestTile(tileKey, explorer, testEarthRadiusMeters, catalog, 0.45F));
    const auto staleOrderedTiles = cache.collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-8.0, -8.0}, {8.0, 8.0});
    if (staleOrderedTiles.size() != 1U) {
        return false;
    }

    LocalSurfaceFlowPatch surfacePatch = buildSphereAnchoredWaterPatch(explorer, testEarthRadiusMeters, 16U, 1.0, 2.0);
    for (auto& cell : surfacePatch.state.cells) {
        cell.mobileDepthMeters = 0.75;
    }
    surfacePatch.hasActiveMobileFlow = true;
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> surfaceSolutes(surfacePatch.state.cells.size());
    const double initialPatchFluidMassKilograms = computeTotalPatchFluidMassKilograms(surfacePatch);
    const std::size_t initialSpanCount = staleOrderedTiles[0U]->volume.spans.size();

    // Simulate a concurrent mutation between collecting orderedTiles and committing the coupled daytime step.
    const float concurrentCementationMarker = 0.91F;
    const bool concurrentMutationApplied =
        cache.mutateResidentTile(tileKey, [&](StratifiedMatterVolumeTile& mutableTile) {
            mutableTile.volume.spans[0U].cementationFraction = concurrentCementationMarker;
        });

    StratifiedDaytimeStepParameters tileParameters{};
    tileParameters.stepDeltaSeconds = 30.0;
    tileParameters.enablePorousSurfaceCoupling = true;
    tileParameters.enableSubsurfaceContinuumStep = true;
    tileParameters.continuumEvolution.percolationSubstepCount = 2U;
    tileParameters.continuumEvolution.enableReactiveMineralTransfer = false;
    tileParameters.continuumEvolution.enableStressControlledWeathering = false;
    tileParameters.continuumEvolution.enableOverhangCollapse = false;
    tileParameters.slopeInstability.enableSlopeInstability = false;
    std::vector<StratifiedDaytimeStepParameters> perTileParameters{tileParameters};
    std::vector<std::uint8_t> acceptedFlags{};

    const LiveStratifiedDaytimeStepOutcome conflictedOutcome =
        coupleOverlappingStratifiedTilesWithSurfaceFlow(cache, staleOrderedTiles, perTileParameters, &surfacePatch,
                                                        &surfaceSolutes, 30.0, false, 1U, nullptr, &acceptedFlags);
    const double patchMassAfterConflictKilograms = computeTotalPatchFluidMassKilograms(surfacePatch);
    const auto residentAfterConflict = cache.findResidentTileCoveringDirection(explorer.up);
    if (!concurrentMutationApplied || !conflictedOutcome.steppedAnyTile || conflictedOutcome.allTileStepsAccepted ||
        conflictedOutcome.anyTileMutated || conflictedOutcome.mutatedTileCount != 0U || acceptedFlags.size() != 1U ||
        acceptedFlags[0U] != 0U || !residentAfterConflict ||
        residentAfterConflict->volume.spans.size() != initialSpanCount ||
        std::abs(residentAfterConflict->volume.spans[0U].cementationFraction - concurrentCementationMarker) > 1.0e-6F ||
        std::abs(patchMassAfterConflictKilograms - initialPatchFluidMassKilograms) > 1.0e-12) {
        std::printf("stratifiedDaytimeCoupling FAIL: concurrent rollback failed (accepted=%d flag=%u "
                    "patchDelta=%.3e)\n",
                    conflictedOutcome.allTileStepsAccepted ? 1 : 0, acceptedFlags.empty() ? 99U : acceptedFlags[0U],
                    patchMassAfterConflictKilograms - initialPatchFluidMassKilograms);
        return false;
    }

    // Retry with a fresh snapshot must commit cleanly and transfer water into the porous tile.
    const auto freshOrderedTiles = cache.collectResidentTilesOverlappingChartBounds(
        explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, {-8.0, -8.0}, {8.0, 8.0});
    const LiveStratifiedDaytimeStepOutcome retryOutcome =
        coupleOverlappingStratifiedTilesWithSurfaceFlow(cache, freshOrderedTiles, perTileParameters, &surfacePatch,
                                                        &surfaceSolutes, 30.0, false, 1U, nullptr, &acceptedFlags);
    const double patchMassAfterRetryKilograms = computeTotalPatchFluidMassKilograms(surfacePatch);
    const auto residentAfterRetry = cache.findResidentTileCoveringDirection(explorer.up);
    if (!retryOutcome.allTileStepsAccepted || acceptedFlags.size() != 1U || acceptedFlags[0U] != 1U ||
        !retryOutcome.anyTileMutated || !residentAfterRetry ||
        residentAfterRetry->volume.spans.size() != initialSpanCount ||
        !(patchMassAfterRetryKilograms < initialPatchFluidMassKilograms)) {
        std::printf("stratifiedDaytimeCoupling FAIL: fresh snapshot retry did not commit cleanly\n");
        return false;
    }
    return true;
}

} // namespace

bool checkLiveDaytimeConcurrentCommitRollbackTests() {
    return verifyAtomicSnapshotCommitAndPointerIdentity() && verifyCoupledSurfaceFlowRollbackOnConcurrentTileMutation();
}

} // namespace derivean::engine::test

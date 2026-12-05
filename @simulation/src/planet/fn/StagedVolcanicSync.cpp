#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/type/World.hpp"

#include "volcanism/fn/VolcanicFlow.hpp"

#include <algorithm>
#include <utility>

namespace derivean::planet {
namespace {

bool hasLiveVolcanicMutations(const Planet& livePlanet, const StagedVolcanicBaseline& base) noexcept {
    const uint64_t liveRev = livePlanet.volcanicDeposits ? livePlanet.volcanicDeposits->revision : 0;
    return livePlanet.ledger.liveVolcanicFelsic != base.liveVolcanicFelsic
        || livePlanet.ledger.liveVolcanicBasalt != base.liveVolcanicBasalt
        || livePlanet.ledger.interiorFelsic != base.interiorFelsic
        || livePlanet.ledger.interiorBasalt != base.interiorBasalt
        || livePlanet.ledger.magmaticWater != base.magmaticWater
        || livePlanet.volcanicDeposits != base.volcanicDeposits
        || liveRev != base.volcanicDepositRevision;
}

} // namespace

StagedVolcanicBaseline captureStagedVolcanicBaseline(const Planet& planet) noexcept {
    return StagedVolcanicBaseline{
        .liveVolcanicFelsic = planet.ledger.liveVolcanicFelsic,
        .liveVolcanicBasalt = planet.ledger.liveVolcanicBasalt,
        .interiorFelsic = planet.ledger.interiorFelsic,
        .interiorBasalt = planet.ledger.interiorBasalt,
        .magmaticWater = planet.ledger.magmaticWater,
        .volcanicDeposits = planet.volcanicDeposits,
        .volcanicDepositRevision = planet.volcanicDeposits ? planet.volcanicDeposits->revision : 0,
    };
}

StagedVolcanicSyncResult syncStagedGeologyWithLiveVolcanism(
    const Planet& livePlanet, StagedGeologyCommit& staged,
    GeologyStepStatus& failureStatusOut, core::Workers* workers, bool publishSurface) {
    if (!hasLiveVolcanicMutations(livePlanet, staged.volcanicBase)) {
        return StagedVolcanicSyncResult::Unchanged;
    }

    // Re-stage cleanly from the post-eruption live Planet at the exact discovered commit boundary
    // so live volcanism arriving before or after staging yields bit-identical rock, CO2, and ledger
    // state without retroactive debits or global crust fallbacks.
    const int prevRetries = staged.stagedPlanet.lastGeologyStatus.retriesUsed;
    Planet restaged;
    GeologyStepStatus status{};
    const double committedYears = stageSingleGeologyStepAtDt(
        livePlanet, staged.committedDtYears, /*allowRetryHalvings=*/false,
        restaged, status, workers, publishSurface);
    if (committedYears <= 0.0) {
        failureStatusOut = status;
        return StagedVolcanicSyncResult::Failed;
    }
    restaged.lastGeologyStatus.retriesUsed = std::max(restaged.lastGeologyStatus.retriesUsed, prevRetries);
    staged.stagedPlanet = std::move(restaged);
    staged.surfacePublished = publishSurface;
    staged.volcanicBase = captureStagedVolcanicBaseline(livePlanet);
    staged.stagedBlocks = {};
    return StagedVolcanicSyncResult::Restaged;
}

volcanism::VolcanicFlowUpdate advanceWorldVolcanicFlows(World& world, double targetSeconds, int maxQuanta) {
    const StagedVolcanicBaseline before = captureStagedVolcanicBaseline(world.planet);
    auto ctx = planetVolcanicFlowContext(world.planet);
    auto update = volcanism::advanceVolcanicFlows(
        world.volcanicFlows, ctx, world.geoSites, targetSeconds, maxQuanta, &world.air);
    if (world.planet.ledger.magmaticWater != before.magmaticWater && !world.planet.crust.magmaticCrust.empty()) {
        world.planet.ledger.magmaticWater = magmaticWaterVolume(world.planet);
    }
    if (hasLiveVolcanicMutations(world.planet, before)) {
        refreshWorldVolcanicMaterialSnapshot(world);
    }
    return update;
}

} // namespace derivean::planet

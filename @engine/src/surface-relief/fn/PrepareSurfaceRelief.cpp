#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <utility>

namespace derivean::engine::surfaceExplorer {

std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(const planetRun::Snapshot& snapshot,
                                                          const std::shared_ptr<const SurfaceRelief>& previous) {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    const auto& columns = *snapshot.columns();
    const auto nextTimestamp =
        liveSurfaceTime::makeLiveSurfaceTimestampFromExactSeconds(snapshot.sample->time.elapsedSeconds);
    const auto nextTimeMode = snapshot.sample->time.mode;
    const bool sameRunIdentity = previous && previous->sourceRunIdentity == snapshot.runIdentity;
    const bool sameMatterRevision = sameRunIdentity && previous->sourceMatterRevision == columns.revision;
    const bool sameRevisionClockJumped = sameMatterRevision && previous->hasSourceTimestamp &&
                                         liveSurfaceTime::isGeologicalEpochJump(true, true, previous->sourceTimestamp,
                                                                                nextTimestamp, nextTimeMode, false);
    if (sameMatterRevision && !sameRevisionClockJumped && previous->planetaryCells &&
        previous->planetaryCells->planetSeed == snapshot.planetSeed && previous->planetaryCells->grid == columns.grid &&
        hasValidPlanetarySurfaceRelief(*previous->planetaryCells)) {
        return previous;
    }

    const auto extracted = acquireAuthoritativeCrustalReliefData(snapshot);
    if (!extracted || !hasValidPlanetarySurfaceRelief(extracted->relief)) {
        return nullptr;
    }

    // Alias the immutable PlanetarySurfaceRelief inside the cached AuthoritativeCrustalReliefData (zero vector copy).
    auto planetary = std::shared_ptr<const PlanetarySurfaceRelief>(extracted, &extracted->relief);
    const std::uint64_t nextBaseRevision = previous ? (previous->baseRevision + 1U) : 1U;
    const auto preservedBolideCraters =
        sameRunIdentity
            ? surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
                  previous->liveBolideCraters,
                  surfaceBolides::ExactBolideTimestamp{columns.impactCraters.elapsedBombardmentWholeSeconds,
                                                       columns.impactCraters.elapsedBombardmentFractionalSeconds})
            : nullptr;
    const auto preservedSeismicEdits = sameRunIdentity ? previous->liveSeismicEdits : nullptr;
    const bool matterRevisionChanged = !sameMatterRevision;
    const bool preserveStratifiedCacheAcrossDayTime =
        sameRunIdentity && previous->stratifiedContinuumCache && nextTimeMode == simulation::time::TimeMode::DayTime &&
        !liveSurfaceTime::isGeologicalEpochJump(true, previous->hasSourceTimestamp, previous->sourceTimestamp,
                                                nextTimestamp, nextTimeMode, matterRevisionChanged);
    // Preserve mutated DayTime 3D stratified continuum tiles across continuous DayTime root-interval advances while
    // resetting cleanly on new runs, Deep Time geological commits, or epoch jumps.
    auto nextStratifiedCache = preserveStratifiedCacheAcrossDayTime
                                   ? previous->stratifiedContinuumCache
                                   : std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::move(planetary),
        .localFlow = nullptr,
        .liveBolideCraters = preservedBolideCraters,
        .liveSeismicEdits = preservedSeismicEdits,
        .stratifiedContinuumCache = std::move(nextStratifiedCache),
        .sourceTimestamp = nextTimestamp,
        .sourceTimeMode = nextTimeMode,
        .hasSourceTimestamp = true,
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = columns.revision,
        .baseRevision = nextBaseRevision,
        .revision = previous ? (previous->revision + 1U) : 1U,
    });
}

std::shared_ptr<const SurfaceRelief> attachLocalSurfaceFlowSnapshot(
    const std::shared_ptr<const SurfaceRelief>& baseRelief, std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow) {
    if (!baseRelief) {
        return nullptr;
    }
    if (baseRelief->localFlow == localFlow) {
        return baseRelief;
    }
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = baseRelief->reference,
        .planetaryCells = baseRelief->planetaryCells,
        .localFlow = std::move(localFlow),
        .liveBolideCraters = baseRelief->liveBolideCraters,
        .liveSeismicEdits = baseRelief->liveSeismicEdits,
        .stratifiedContinuumCache = baseRelief->stratifiedContinuumCache,
        .sourceTimestamp = baseRelief->sourceTimestamp,
        .sourceTimeMode = baseRelief->sourceTimeMode,
        .hasSourceTimestamp = baseRelief->hasSourceTimestamp,
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

std::shared_ptr<const SurfaceRelief> attachLiveBolideCraterLedger(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<const surfaceBolides::LiveBolideCraterLedger> liveBolideCraters) {
    if (!baseRelief) {
        return nullptr;
    }
    if (baseRelief->liveBolideCraters == liveBolideCraters) {
        return baseRelief;
    }
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = baseRelief->reference,
        .planetaryCells = baseRelief->planetaryCells,
        .localFlow = baseRelief->localFlow,
        .liveBolideCraters = std::move(liveBolideCraters),
        .liveSeismicEdits = baseRelief->liveSeismicEdits,
        .stratifiedContinuumCache = baseRelief->stratifiedContinuumCache,
        .sourceTimestamp = baseRelief->sourceTimestamp,
        .sourceTimeMode = baseRelief->sourceTimeMode,
        .hasSourceTimestamp = baseRelief->hasSourceTimestamp,
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

std::shared_ptr<const SurfaceRelief> attachLiveSeismicLedger(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<const seismicMechanics::LiveSeismicLedger> liveSeismicEdits) {
    if (!baseRelief) {
        return nullptr;
    }
    if (baseRelief->liveSeismicEdits == liveSeismicEdits) {
        return baseRelief;
    }
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = baseRelief->reference,
        .planetaryCells = baseRelief->planetaryCells,
        .localFlow = baseRelief->localFlow,
        .liveBolideCraters = baseRelief->liveBolideCraters,
        .liveSeismicEdits = std::move(liveSeismicEdits),
        .stratifiedContinuumCache = baseRelief->stratifiedContinuumCache,
        .sourceTimestamp = baseRelief->sourceTimestamp,
        .sourceTimeMode = baseRelief->sourceTimeMode,
        .hasSourceTimestamp = baseRelief->hasSourceTimestamp,
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

std::shared_ptr<const SurfaceRelief> attachStratifiedContinuumTileCache(
    const std::shared_ptr<const SurfaceRelief>& baseRelief,
    std::shared_ptr<stratifiedContinuum::StratifiedMatterVolumeTileCache> stratifiedContinuumCache) {
    if (!baseRelief) {
        return nullptr;
    }
    if (baseRelief->stratifiedContinuumCache == stratifiedContinuumCache) {
        return baseRelief;
    }
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = baseRelief->reference,
        .planetaryCells = baseRelief->planetaryCells,
        .localFlow = baseRelief->localFlow,
        .liveBolideCraters = baseRelief->liveBolideCraters,
        .liveSeismicEdits = baseRelief->liveSeismicEdits,
        .stratifiedContinuumCache = std::move(stratifiedContinuumCache),
        .sourceTimestamp = baseRelief->sourceTimestamp,
        .sourceTimeMode = baseRelief->sourceTimeMode,
        .hasSourceTimestamp = baseRelief->hasSourceTimestamp,
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

} // namespace derivean::engine::surfaceExplorer

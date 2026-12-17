#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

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
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto* crustalSurface = findAuthoritativeCrustalSurfaceState(snapshot);
    const bool usesCrustalSurface = hasUsableCrustalSurfaceState(snapshot);
    const std::uint64_t snapshotCrustalRevision =
        (usesCrustalSurface && crustalSurface != nullptr) ? crustalSurface->revision : 0U;

    const bool crustalMatches =
        previous && previous->planetaryCells &&
        previous->planetaryCells->usesCrustalSurfaceGrid == usesCrustalSurface &&
        previous->planetaryCells->sourceCrustalSurfaceRevision == snapshotCrustalRevision &&
        (!usesCrustalSurface ? (previous->planetaryCells->grid == matter.grid)
                             : (previous->planetaryCells->grid != nullptr && crustalSurface != nullptr &&
                                previous->planetaryCells->grid->subdivisionLevel == crustalSurface->subdivisionLevel &&
                                previous->planetaryCells->grid->totalCellCount == crustalSurface->cellCount));
    if (previous && previous->sourceRunIdentity == snapshot.runIdentity &&
        previous->sourceMatterRevision == fields.revision &&
        previous->planetaryCells->planetSeed == snapshot.planetSeed && crustalMatches &&
        hasValidPlanetarySurfaceRelief(*previous->planetaryCells)) {
        return previous;
    }

    const auto extracted = acquireAuthoritativeCrustalReliefData(snapshot);
    if (!extracted || !extracted->surfaceGrid || extracted->surfaceGrid->totalCellCount == 0U) {
        return nullptr;
    }

    PlanetarySurfaceRelief builtPlanetary = buildPlanetarySurfaceRelief(
        extracted->surfaceGrid, extracted->meanSurfaceRadiusMeters, extracted->cellElevationsMeters,
        extracted->cellSurfaceTemperaturesKelvin, extracted->cellTopMatteAlbedosRgb, true,
        extracted->cellHorizonElevationsMeters, extracted->cellPlasticDamages, extracted->cellStratigraphy,
        extracted->usesCrustalSurfaceGrid, extracted->sourceCrustalSurfaceRevision, extracted->cellSlopeMagnitudes,
        extracted->impactCatalog, extracted->impactSpatialIndex, extracted->crustalSurface, snapshot.runIdentity,
        fields.revision, extracted->planetSeed);
    if (extracted->hasAuthoritativeMoltenSurface) {
        builtPlanetary.cellMobileFluidDepthMeters = extracted->cellMobileFluidDepthMeters;
        builtPlanetary.cellLiquidMassFractions = extracted->cellLiquidMassFractions;
        builtPlanetary.cellSolidusTemperaturesKelvin = extracted->cellSolidusTemperaturesKelvin;
        builtPlanetary.cellLiquidusTemperaturesKelvin = extracted->cellLiquidusTemperaturesKelvin;
        builtPlanetary.cellMeltPercolationThresholds = extracted->cellMeltPercolationThresholds;
        builtPlanetary.cellHasNearbyMoltenFluid = extracted->cellHasNearbyMoltenFluid;
        refreshPlanetarySurfaceReliefBounds(builtPlanetary);
    }
    if (builtPlanetary.regionalCascadeCache != nullptr) {
        builtPlanetary.hasSurfaceGaps = true;
    }
    auto planetary = std::make_shared<const PlanetarySurfaceRelief>(std::move(builtPlanetary));

    const std::uint64_t nextBaseRevision = previous ? (previous->baseRevision + 1U) : 1U;
    const auto preservedBolideCraters =
        (previous && previous->sourceRunIdentity == snapshot.runIdentity) ? previous->liveBolideCraters : nullptr;
    const auto preservedSeismicEdits =
        (previous && previous->sourceRunIdentity == snapshot.runIdentity) ? previous->liveSeismicEdits : nullptr;
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::move(planetary),
        .localFlow = nullptr,
        .liveBolideCraters = preservedBolideCraters,
        .liveSeismicEdits = preservedSeismicEdits,
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = fields.revision,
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
        .sourceRunIdentity = baseRelief->sourceRunIdentity,
        .sourceMatterRevision = baseRelief->sourceMatterRevision,
        .baseRevision = baseRelief->baseRevision,
        .revision = baseRelief->revision + 1U,
    });
}

} // namespace derivean::engine::surfaceExplorer

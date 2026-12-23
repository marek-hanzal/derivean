#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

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
    if (previous && previous->sourceRunIdentity == snapshot.runIdentity &&
        previous->sourceMatterRevision == columns.revision && previous->planetaryCells &&
        previous->planetaryCells->planetSeed == snapshot.planetSeed && previous->planetaryCells->grid == columns.grid &&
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
        extracted->cellHorizonElevationsMeters, extracted->cellPlasticDamages, extracted->cellStratigraphy, false,
        columns.revision, extracted->cellSlopeMagnitudes, extracted->impactCatalog, extracted->impactSpatialIndex,
        snapshot.runIdentity, columns.revision, extracted->planetSeed);
    bool needsBoundsRefresh = false;
    if (extracted->hasAuthoritativeMoltenSurface) {
        builtPlanetary.cellMobileFluidDepthMeters = extracted->cellMobileFluidDepthMeters;
        builtPlanetary.cellLiquidMassFractions = extracted->cellLiquidMassFractions;
        builtPlanetary.cellSolidusTemperaturesKelvin = extracted->cellSolidusTemperaturesKelvin;
        builtPlanetary.cellLiquidusTemperaturesKelvin = extracted->cellLiquidusTemperaturesKelvin;
        builtPlanetary.cellMeltPercolationThresholds = extracted->cellMeltPercolationThresholds;
        builtPlanetary.cellHasNearbyMoltenFluid = extracted->cellHasNearbyMoltenFluid;
        needsBoundsRefresh = true;
    }
    if (extracted->hasSolidifiedBasaltCrust) {
        builtPlanetary.cellSolidifiedBasaltCrustWeight = extracted->cellSolidifiedBasaltCrustWeight;
        if (extracted->hasAnyPartialMelt && !extracted->hasAuthoritativeMoltenSurface) {
            builtPlanetary.cellLiquidMassFractions = extracted->cellLiquidMassFractions;
            builtPlanetary.cellMeltPercolationThresholds = extracted->cellMeltPercolationThresholds;
        }
        needsBoundsRefresh = true;
    }
    if (extracted->hasAuthoritativeSurfaceWater) {
        builtPlanetary.hydrosphere.surfaceGravityMetersPerSecondSquared =
            extracted->hydrosphere.surfaceGravityMetersPerSecondSquared;
        builtPlanetary.hydrosphere.cellWaterDepthMeters = extracted->hydrosphere.cellWaterDepthMeters;
        builtPlanetary.hydrosphere.cellWaterSurfaceElevationMeters =
            extracted->hydrosphere.cellWaterSurfaceElevationMeters;
        if (extracted->hasAuthoritativeSeaIce) {
            builtPlanetary.hydrosphere.cellSurfaceIceFraction = extracted->hydrosphere.cellSurfaceIceFraction;
            builtPlanetary.hydrosphere.cellSeaIceThicknessMeters = extracted->hydrosphere.cellSeaIceThicknessMeters;
        }
        if (extracted->hydrosphere.cellOceanSignificantWaveHeightMeters.size() ==
            extracted->hydrosphere.cellWaterDepthMeters.size()) {
            builtPlanetary.hydrosphere.cellOceanSignificantWaveHeightMeters =
                extracted->hydrosphere.cellOceanSignificantWaveHeightMeters;
            builtPlanetary.hydrosphere.cellOceanPeakWavePeriodSeconds =
                extracted->hydrosphere.cellOceanPeakWavePeriodSeconds;
            builtPlanetary.hydrosphere.cellOceanWindDirectionX = extracted->hydrosphere.cellOceanWindDirectionX;
            builtPlanetary.hydrosphere.cellOceanWindDirectionY = extracted->hydrosphere.cellOceanWindDirectionY;
            builtPlanetary.hydrosphere.cellOceanWindDirectionZ = extracted->hydrosphere.cellOceanWindDirectionZ;
        }
        needsBoundsRefresh = true;
    }
    if (needsBoundsRefresh) {
        refreshPlanetarySurfaceReliefBounds(builtPlanetary);
    }

    auto planetary = std::make_shared<const PlanetarySurfaceRelief>(std::move(builtPlanetary));
    const std::uint64_t nextBaseRevision = previous ? (previous->baseRevision + 1U) : 1U;
    const auto preservedBolideCraters =
        (previous && previous->sourceRunIdentity == snapshot.runIdentity)
            ? surfaceBolides::reconcileLiveBolideCraterLedgerWithCommittedBombardment(
                  previous->liveBolideCraters,
                  surfaceBolides::ExactBolideTimestamp{columns.impactCraters.elapsedBombardmentWholeSeconds,
                                                       columns.impactCraters.elapsedBombardmentFractionalSeconds})
            : nullptr;
    const auto preservedSeismicEdits =
        (previous && previous->sourceRunIdentity == snapshot.runIdentity) ? previous->liveSeismicEdits : nullptr;
    return std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::move(planetary),
        .localFlow = nullptr,
        .liveBolideCraters = preservedBolideCraters,
        .liveSeismicEdits = preservedSeismicEdits,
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

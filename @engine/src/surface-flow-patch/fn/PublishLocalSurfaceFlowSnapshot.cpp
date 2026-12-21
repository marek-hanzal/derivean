// Cohesive single-tile local surface-flow snapshot publisher (286 lines): allocates snapshot buffers, computes
// wave/solidification telemetry and quiescent ambient skin state, blends unvisited neighborhood apron cells, and
// publishes single-tile and ambient-only surface-flow snapshots.
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {

std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> allocateLocalSurfaceFlowSnapshotBuffer(
    LocalSurfaceFlowPatch& patch, std::uint32_t snapshotSideCells, std::uint64_t explicitPatchRevision) {
    const std::size_t cellCount =
        static_cast<std::size_t>(snapshotSideCells) * static_cast<std::size_t>(snapshotSideCells);
    const double halfExtent = 0.5 * static_cast<double>(snapshotSideCells) * patch.cellSpacingMeters;
    const double maximumCornerArc = (halfExtent * 1.48) / std::max(patch.planetRadiusMeters, 1.0);

    auto snapshot = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
    snapshot->centerDirectionUnit = patch.centerDirectionUnit;
    snapshot->eastAxisUnit = patch.eastAxisUnit;
    snapshot->southAxisUnit = patch.southAxisUnit;
    snapshot->planetRadiusMeters = patch.planetRadiusMeters;
    snapshot->minimumNormalDot = std::cos(maximumCornerArc);
    snapshot->gridSideCells = snapshotSideCells;
    snapshot->cellSpacingMeters = patch.cellSpacingMeters;
    snapshot->halfExtentMeters = halfExtent;
    snapshot->edgeBlendMarginMeters = patch.edgeBlendMarginMeters;
    snapshot->sessionElapsedSeconds = std::max(0.0, patch.localElapsedSeconds);
    snapshot->worldCrustSeed = surfaceExplorer::derivePlanetaryBasaltCrustSeed(patch.planetSeed);
    patch.patchRevision = explicitPatchRevision != 0U ? explicitPatchRevision : (patch.patchRevision + 1U);
    snapshot->patchRevision = patch.patchRevision;
    snapshot->hasActiveMobileFlow = true;
    snapshot->useUniformAmbientShaderCooling = false;

    snapshot->surfaceElevationMeters.resize(cellCount);
    snapshot->temperatureKelvin.resize(cellCount);
    snapshot->bulkTemperatureKelvin.resize(cellCount);
    snapshot->liquidMassFraction.resize(cellCount);
    snapshot->mobileDepthMeters.resize(cellCount);
    snapshot->accretedBedThicknessMeters.resize(cellCount);
    snapshot->matteAlbedoRgb.resize(cellCount);
    return snapshot;
}

void populateActiveSurfaceFlowSnapshotTelemetry(const LocalSurfaceFlowPatch& patch,
                                                surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                                const LocalSurfaceFlowPatch* referenceWetPatch) noexcept {
    const LocalSurfaceFlowPatch& telemetrySource =
        (patch.hasActiveMobileFlow || referenceWetPatch == nullptr) ? patch : *referenceWetPatch;
    const std::size_t cellCount = telemetrySource.state.cells.size();
    const double defaultArea = telemetrySource.cellSpacingMeters * telemetrySource.cellSpacingMeters;
    const bool hasGraphAreas =
        telemetrySource.sharedGraph && telemetrySource.sharedGraph->cellAreasSquareMeters.size() == cellCount;

    double peakWaveHeight = 0.0;
    double peakSolidified = 0.0;
    double totalSolidifiedVolume = 0.0;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = telemetrySource.state.cells[index];
        const double elevation = cell.bedElevationMeters + cell.mobileDepthMeters;
        const double cellArea = hasGraphAreas ? telemetrySource.sharedGraph->cellAreasSquareMeters[index] : defaultArea;
        if (cell.mobileDepthMeters > 0.05 && index < telemetrySource.cellBaseElevationsMeters.size()) {
            peakWaveHeight = std::max(peakWaveHeight, elevation - telemetrySource.cellBaseElevationsMeters[index]);
        }
        peakSolidified = std::max(peakSolidified, cell.accretedBedThicknessMeters);
        totalSolidifiedVolume += cell.accretedBedThicknessMeters * cellArea;
    }
    snapshot.peakWaveHeightMeters = peakWaveHeight;
    snapshot.peakSolidifiedThicknessMeters = peakSolidified;
    snapshot.totalSolidifiedVolumeCubicMeters = totalSolidifiedVolume;
    snapshot.sessionElapsedSeconds = std::max(0.0, telemetrySource.localElapsedSeconds);

    AmbientQuiescentSkinState ambientSkin = solveQuiescentAmbientSkinState(telemetrySource);
    const auto& ambientReference = telemetrySource.quiescentAmbientReference;
    if (!(ambientSkin.referenceBulkTemperatureKelvin > 0.0) && ambientReference.valid) {
        ambientSkin = AmbientQuiescentSkinState{
            .referenceBulkTemperatureKelvin = ambientReference.referenceBulkTemperatureKelvin,
            .referenceInitialSkinTemperatureKelvin = ambientReference.referenceInitialSkinTemperatureKelvin,
            .quiescentSkinTemperatureKelvin = ambientReference.referenceInitialSkinTemperatureKelvin,
            .solidusTemperatureKelvin = ambientReference.referenceCell.solidusTemperatureKelvin,
            .liquidusTemperatureKelvin = ambientReference.referenceCell.liquidusTemperatureKelvin,
        };
    }
    snapshot.ambientSkinReferenceBulkKelvin = ambientSkin.referenceBulkTemperatureKelvin;
    snapshot.ambientSkinReferenceInitialKelvin = ambientSkin.referenceInitialSkinTemperatureKelvin;
    snapshot.ambientSkinTemperatureKelvin = ambientSkin.quiescentSkinTemperatureKelvin;
    snapshot.ambientSkinSolidusKelvin = ambientSkin.solidusTemperatureKelvin;
    snapshot.ambientSkinLiquidusKelvin = ambientSkin.liquidusTemperatureKelvin;
    if (ambientReference.valid && ambientReference.referenceCell.meltPercolationThreshold > 0.0) {
        snapshot.ambientSkinPercolationThreshold =
            std::clamp(ambientReference.referenceCell.meltPercolationThreshold, 0.05, 0.95);
    }
}

void blendUnvisitedNeighborhoodApronCell(const LocalSurfaceFlowPatch& activePatch,
                                         const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                         double localEastMeters, double localSouthMeters, double baseElevationMeters,
                                         float baseTemperatureKelvin, float baseMobileDepthMeters,
                                         double& elevationMetersOut, float& temperatureKelvinOut) noexcept {
    const bool apronCellIsWet =
        static_cast<double>(baseMobileDepthMeters) > simulation::surfaceFlow::defaultWettingThresholdMeters;
    if (!apronCellIsWet) {
        // Strict wet/dry phase isolation: never smear wet rim temperatures or wave elevations onto dry solid rock.
        elevationMetersOut = baseElevationMeters;
        temperatureKelvinOut = baseTemperatureKelvin;
        return;
    }

    const float ambientBaseTemperature =
        surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, baseTemperatureKelvin);
    elevationMetersOut = baseElevationMeters;
    temperatureKelvinOut = ambientBaseTemperature;

    const std::uint32_t side = activePatch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (!activePatch.hasActiveMobileFlow || side == 0U || activePatch.state.cells.size() != cellCount ||
        activePatch.cellBaseElevationsMeters.size() != cellCount ||
        activePatch.cellSkinTemperaturesKelvin.size() != cellCount || !(activePatch.cellSpacingMeters > 0.0)) {
        return;
    }
    const double tileHalfExtentMeters = 0.5 * static_cast<double>(side) * activePatch.cellSpacingMeters;
    const double spacingMeters = activePatch.cellSpacingMeters;
    const double columnCoordinate =
        std::clamp((localEastMeters + tileHalfExtentMeters) / spacingMeters - 0.5, 0.0, static_cast<double>(side - 1U));
    const double rowCoordinate = std::clamp((localSouthMeters + tileHalfExtentMeters) / spacingMeters - 0.5, 0.0,
                                            static_cast<double>(side - 1U));
    const std::size_t firstColumn = static_cast<std::size_t>(columnCoordinate);
    const std::size_t firstRow = static_cast<std::size_t>(rowCoordinate);
    const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(side - 1U));
    const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(side - 1U));
    const double weightEast = columnCoordinate - static_cast<double>(firstColumn);
    const double weightSouth = rowCoordinate - static_cast<double>(firstRow);

    double wetWeightSum = 0.0;
    double elevationDeltaSum = 0.0;
    double skinTemperatureSum = 0.0;
    const auto accumulateWetRim = [&](std::size_t row, std::size_t column, double weight) noexcept {
        const std::size_t cellIndex = row * side + column;
        const auto& cell = activePatch.state.cells[cellIndex];
        if (!(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            return;
        }
        wetWeightSum += weight;
        elevationDeltaSum += weight * ((cell.bedElevationMeters + cell.mobileDepthMeters) -
                                       activePatch.cellBaseElevationsMeters[cellIndex]);
        skinTemperatureSum += weight * activePatch.cellSkinTemperaturesKelvin[cellIndex];
    };
    accumulateWetRim(firstRow, firstColumn, (1.0 - weightEast) * (1.0 - weightSouth));
    accumulateWetRim(firstRow, secondColumn, weightEast * (1.0 - weightSouth));
    accumulateWetRim(secondRow, firstColumn, (1.0 - weightEast) * weightSouth);
    accumulateWetRim(secondRow, secondColumn, weightEast * weightSouth);
    if (!(wetWeightSum > 1.0e-6)) {
        return;
    }
    const double rimElevationDelta = elevationDeltaSum / wetWeightSum;
    const double rimSkinTemperature = skinTemperatureSum / wetWeightSum;

    const double outsideBoxMeters =
        std::max(0.0, std::max(std::abs(localEastMeters), std::abs(localSouthMeters)) - tileHalfExtentMeters);
    const double radialDistanceMeters = std::hypot(localEastMeters, localSouthMeters);
    const double tileCornerRadiusMeters = tileHalfExtentMeters * std::numbers::sqrt2;
    constexpr double boxFadeDistanceMeters = 24.0;
    const double outerBlendStartRadiusMeters =
        std::max(tileCornerRadiusMeters + 6.0, snapshot.halfExtentMeters - snapshot.edgeBlendMarginMeters);
    const double boxProgress = std::clamp(outsideBoxMeters / boxFadeDistanceMeters, 0.0, 1.0);
    const double radialProgress = std::clamp((radialDistanceMeters - tileCornerRadiusMeters) /
                                                 std::max(1.0, outerBlendStartRadiusMeters - tileCornerRadiusMeters),
                                             0.0, 1.0);
    const double progress = std::max(boxProgress, radialProgress);
    const double quinticToAmbient =
        progress * progress * progress * (10.0 - 15.0 * progress + 6.0 * progress * progress);
    const double activeRimTaper = 1.0 - quinticToAmbient;

    elevationMetersOut = baseElevationMeters + rimElevationDelta * activeRimTaper;
    temperatureKelvinOut =
        static_cast<float>(static_cast<double>(ambientBaseTemperature) +
                           (rimSkinTemperature - static_cast<double>(ambientBaseTemperature)) * activeRimTaper);
}

std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishAmbientOnlySurfaceFlowSnapshot(
    QuiescentAmbientOceanReference& reference, double sessionElapsedSeconds, std::uint64_t completedCanonicalSubsteps) {
    if (!reference.valid || !std::isfinite(sessionElapsedSeconds) || !(sessionElapsedSeconds > 0.0)) {
        return nullptr;
    }
    const AmbientQuiescentSkinState ambientSkin =
        solveQuiescentAmbientSkinStateIncremental(reference, sessionElapsedSeconds, completedCanonicalSubsteps);
    if (!(ambientSkin.referenceBulkTemperatureKelvin > 0.0) || !(ambientSkin.quiescentSkinTemperatureKelvin > 0.0) ||
        !(ambientSkin.liquidusTemperatureKelvin > ambientSkin.solidusTemperatureKelvin)) {
        return nullptr;
    }

    auto snapshot = std::make_shared<surfaceExplorer::LocalSurfaceFlowSnapshot>();
    snapshot->centerDirectionUnit = {0.0, 0.0, 0.0};
    snapshot->eastAxisUnit = {1.0, 0.0, 0.0};
    snapshot->southAxisUnit = {0.0, 0.0, 1.0};
    snapshot->planetRadiusMeters = 6.371e6;
    snapshot->minimumNormalDot = 2.0;
    snapshot->gridSideCells = 2U;
    snapshot->cellSpacingMeters = 1.0;
    snapshot->halfExtentMeters = 1.0;
    snapshot->edgeBlendMarginMeters = 0.0;
    snapshot->minimumElevationMeters = 1.0e9;
    snapshot->maximumElevationMeters = -1.0e9;
    snapshot->ambientSkinReferenceBulkKelvin = ambientSkin.referenceBulkTemperatureKelvin;
    snapshot->ambientSkinReferenceInitialKelvin = ambientSkin.referenceInitialSkinTemperatureKelvin;
    snapshot->ambientSkinTemperatureKelvin = ambientSkin.quiescentSkinTemperatureKelvin;
    snapshot->ambientSkinSolidusKelvin = ambientSkin.solidusTemperatureKelvin;
    snapshot->ambientSkinLiquidusKelvin = ambientSkin.liquidusTemperatureKelvin;
    snapshot->ambientSkinPercolationThreshold =
        std::clamp(reference.referenceCell.meltPercolationThreshold, 0.05, 0.95);
    snapshot->sessionElapsedSeconds = sessionElapsedSeconds;
    snapshot->patchRevision = 0U;
    snapshot->hasActiveMobileFlow = true;
    snapshot->ambientOnly = true;
    snapshot->useUniformAmbientShaderCooling = false;
    snapshot->surfaceElevationMeters.assign(4U, 0.0);
    snapshot->temperatureKelvin.assign(4U, static_cast<float>(ambientSkin.quiescentSkinTemperatureKelvin));
    snapshot->bulkTemperatureKelvin.assign(4U, static_cast<float>(ambientSkin.referenceBulkTemperatureKelvin));
    snapshot->liquidMassFraction.assign(4U, 0.0f);
    snapshot->mobileDepthMeters.assign(4U, 0.0f);
    snapshot->accretedBedThicknessMeters.assign(4U, 0.0f);
    snapshot->matteAlbedoRgb.assign(4U, glm::vec3{0.0f, 0.0f, 0.0f});
    return snapshot;
}

std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishLocalSurfaceFlowSnapshot(
    LocalSurfaceFlowPatch& patch, std::uint64_t explicitPatchRevision) {
    if (!patch.hasActiveMobileFlow) {
        patch.snapshot.reset();
        return nullptr;
    }
    const std::uint32_t side = patch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    auto snapshot = allocateLocalSurfaceFlowSnapshotBuffer(patch, side, explicitPatchRevision);
    const bool hasSkinTemperatures = patch.cellSkinTemperaturesKelvin.size() == cellCount;
    const bool hasBaseAlbedos = patch.cellBaseMatteAlbedosRgb.size() == cellCount;
    const bool hasInitialSkinTemperatures = patch.cellInitialSkinTemperaturesKelvin.size() == cellCount;
    const bool hasInitialBulkTemperatures = patch.cellInitialBulkTemperaturesKelvin.size() == cellCount;

    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();

    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = patch.state.cells[index];
        const double elevation = cell.bedElevationMeters + cell.mobileDepthMeters;
        const double radiatingSkinTemperature =
            hasSkinTemperatures ? patch.cellSkinTemperaturesKelvin[index] : cell.temperatureKelvin;
        const double initialSkinTemperature = hasInitialSkinTemperatures
                                                  ? static_cast<double>(patch.cellInitialSkinTemperaturesKelvin[index])
                                                  : radiatingSkinTemperature;
        const double initialBulkTemperature = hasInitialBulkTemperatures
                                                  ? static_cast<double>(patch.cellInitialBulkTemperaturesKelvin[index])
                                                  : cell.temperatureKelvin;
        const double effectiveBulkTemperature = resolveEffectiveMagmaBulkTemperatureKelvin(
            cell.temperatureKelvin, initialBulkTemperature, initialSkinTemperature);
        const glm::vec3 baseMatteAlbedoRgb =
            hasBaseAlbedos ? patch.cellBaseMatteAlbedosRgb[index] : surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
        snapshot->surfaceElevationMeters[index] = elevation;
        snapshot->temperatureKelvin[index] = static_cast<float>(radiatingSkinTemperature);
        snapshot->bulkTemperatureKelvin[index] = static_cast<float>(effectiveBulkTemperature);
        snapshot->liquidMassFraction[index] = static_cast<float>(cell.liquidMassFraction);
        snapshot->mobileDepthMeters[index] = static_cast<float>(cell.mobileDepthMeters);
        snapshot->accretedBedThicknessMeters[index] = static_cast<float>(cell.accretedBedThicknessMeters);
        snapshot->matteAlbedoRgb[index] =
            evaluateLocalFlowCellMatteAlbedoRgb(baseMatteAlbedoRgb, initialSkinTemperature, radiatingSkinTemperature,
                                                cell.mobileDepthMeters, cell.accretedBedThicknessMeters);

        minimumElevation = std::min(minimumElevation, elevation);
        maximumElevation = std::max(maximumElevation, elevation);
    }
    snapshot->minimumElevationMeters = minimumElevation;
    snapshot->maximumElevationMeters = maximumElevation;
    populateActiveSurfaceFlowSnapshotTelemetry(patch, *snapshot);
    patch.snapshot = snapshot;
    return snapshot;
}

} // namespace derivean::engine::surfaceFlowPatch

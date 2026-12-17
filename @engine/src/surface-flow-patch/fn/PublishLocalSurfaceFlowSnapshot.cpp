#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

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
    patch.patchRevision = explicitPatchRevision != 0U ? explicitPatchRevision : (patch.patchRevision + 1U);
    snapshot->patchRevision = patch.patchRevision;
    snapshot->hasActiveMobileFlow = true;

    snapshot->surfaceElevationMeters.resize(cellCount);
    snapshot->temperatureKelvin.resize(cellCount);
    snapshot->liquidMassFraction.resize(cellCount);
    snapshot->mobileDepthMeters.resize(cellCount);
    snapshot->accretedBedThicknessMeters.resize(cellCount);
    snapshot->matteAlbedoRgb.resize(cellCount);
    return snapshot;
}

void populateActiveSurfaceFlowSnapshotTelemetry(const LocalSurfaceFlowPatch& patch,
                                                surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot) noexcept {
    const std::size_t cellCount = patch.state.cells.size();
    const double defaultArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
    const bool hasGraphAreas = patch.sharedGraph && patch.sharedGraph->cellAreasSquareMeters.size() == cellCount;

    double peakWaveHeight = 0.0;
    double peakSolidified = 0.0;
    double totalSolidifiedVolume = 0.0;
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = patch.state.cells[index];
        const double elevation = cell.bedElevationMeters + cell.mobileDepthMeters;
        const double cellArea = hasGraphAreas ? patch.sharedGraph->cellAreasSquareMeters[index] : defaultArea;
        if (cell.mobileDepthMeters > 0.05) {
            peakWaveHeight = std::max(peakWaveHeight, elevation - patch.cellBaseElevationsMeters[index]);
        }
        peakSolidified = std::max(peakSolidified, cell.accretedBedThicknessMeters);
        totalSolidifiedVolume += cell.accretedBedThicknessMeters * cellArea;
    }
    snapshot.peakWaveHeightMeters = peakWaveHeight;
    snapshot.peakSolidifiedThicknessMeters = peakSolidified;
    snapshot.totalSolidifiedVolumeCubicMeters = totalSolidifiedVolume;
    const AmbientQuiescentSkinState ambientSkin = solveQuiescentAmbientSkinState(patch);
    snapshot.ambientSkinReferenceBulkKelvin = ambientSkin.referenceBulkTemperatureKelvin;
    snapshot.ambientSkinReferenceInitialKelvin = ambientSkin.referenceInitialSkinTemperatureKelvin;
    snapshot.ambientSkinTemperatureKelvin = ambientSkin.quiescentSkinTemperatureKelvin;
    snapshot.ambientSkinSolidusKelvin = ambientSkin.solidusTemperatureKelvin;
    snapshot.ambientSkinLiquidusKelvin = ambientSkin.liquidusTemperatureKelvin;
}

void blendUnvisitedNeighborhoodApronCell(const LocalSurfaceFlowPatch& activePatch,
                                         const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                         double localEastMeters, double localSouthMeters, double baseElevationMeters,
                                         float baseTemperatureKelvin, double& elevationMetersOut,
                                         float& temperatureKelvinOut) noexcept {
    const float ambientBaseTemperature =
        surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(snapshot, baseTemperatureKelvin);
    elevationMetersOut = baseElevationMeters;
    temperatureKelvinOut = ambientBaseTemperature;

    const std::uint32_t side = activePatch.gridSideCells;
    const std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
    if (side == 0U || activePatch.state.cells.size() != cellCount ||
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

    const auto readRimDeltas = [&](std::size_t row, std::size_t column, double& elevationDeltaOut,
                                   double& skinTemperatureOut) noexcept {
        const std::size_t cellIndex = row * side + column;
        const auto& cell = activePatch.state.cells[cellIndex];
        elevationDeltaOut =
            (cell.bedElevationMeters + cell.mobileDepthMeters) - activePatch.cellBaseElevationsMeters[cellIndex];
        skinTemperatureOut = activePatch.cellSkinTemperaturesKelvin[cellIndex];
    };
    double deltaNorthWest = 0.0;
    double deltaNorthEast = 0.0;
    double deltaSouthWest = 0.0;
    double deltaSouthEast = 0.0;
    double skinNorthWest = 0.0;
    double skinNorthEast = 0.0;
    double skinSouthWest = 0.0;
    double skinSouthEast = 0.0;
    readRimDeltas(firstRow, firstColumn, deltaNorthWest, skinNorthWest);
    readRimDeltas(firstRow, secondColumn, deltaNorthEast, skinNorthEast);
    readRimDeltas(secondRow, firstColumn, deltaSouthWest, skinSouthWest);
    readRimDeltas(secondRow, secondColumn, deltaSouthEast, skinSouthEast);

    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    const double rimElevationDelta = weightNorthWest * deltaNorthWest + weightNorthEast * deltaNorthEast +
                                     weightSouthWest * deltaSouthWest + weightSouthEast * deltaSouthEast;
    const double rimSkinTemperature = weightNorthWest * skinNorthWest + weightNorthEast * skinNorthEast +
                                      weightSouthWest * skinSouthWest + weightSouthEast * skinSouthEast;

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
    snapshot->patchRevision = 0U;
    snapshot->hasActiveMobileFlow = true;
    snapshot->ambientOnly = true;
    snapshot->surfaceElevationMeters.assign(4U, 0.0);
    snapshot->temperatureKelvin.assign(4U, static_cast<float>(ambientSkin.quiescentSkinTemperatureKelvin));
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
        const glm::vec3 baseMatteAlbedoRgb =
            hasBaseAlbedos ? patch.cellBaseMatteAlbedosRgb[index] : surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
        snapshot->surfaceElevationMeters[index] = elevation;
        snapshot->temperatureKelvin[index] = static_cast<float>(radiatingSkinTemperature);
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

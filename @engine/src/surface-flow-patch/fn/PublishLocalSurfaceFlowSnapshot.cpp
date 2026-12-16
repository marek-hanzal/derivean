#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"

#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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

    double minimumElevation = std::numeric_limits<double>::max();
    double maximumElevation = std::numeric_limits<double>::lowest();

    for (std::size_t index = 0U; index < cellCount; ++index) {
        const auto& cell = patch.state.cells[index];
        const double elevation = cell.bedElevationMeters + cell.mobileDepthMeters;
        snapshot->surfaceElevationMeters[index] = elevation;
        snapshot->temperatureKelvin[index] = static_cast<float>(cell.temperatureKelvin);
        snapshot->liquidMassFraction[index] = static_cast<float>(cell.liquidMassFraction);
        snapshot->mobileDepthMeters[index] = static_cast<float>(cell.mobileDepthMeters);
        snapshot->accretedBedThicknessMeters[index] = static_cast<float>(cell.accretedBedThicknessMeters);
        snapshot->matteAlbedoRgb[index] = surfaceExplorer::computeMatteSurfaceAlbedoRgb(
            static_cast<double>(patch.cellIronFractions[index]), cell.liquidMassFraction, cell.temperatureKelvin);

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

#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::uint32_t baseOverlayParallelRowsPerStrip = 8U;

[[nodiscard]] bool populateNeighborhoodBaseOverlayRowRange(
    const LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& localColumnCache, std::uint32_t snapshotSide, double spacing,
    double halfExtent, std::uint32_t beginRow, std::uint32_t endRow, LocalSurfaceFlowBaseOverlayCache& overlayOut,
    const std::stop_token& cancellation) {
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeElevationHint = std::numeric_limits<std::uint32_t>::max();
    for (std::uint32_t row = beginRow; row < endRow; ++row) {
        if (cancellation.stop_requested()) {
            return false;
        }
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                               patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));

            AuthoritativeFlowColumnData interpolated =
                sampleAuthoritativeFlowColumnAtDirection(planetSnapshot, direction, hint, localColumnCache);
            if (!interpolated.valid) {
                return false;
            }
            surfaceExplorer::OceanAndSeaIceSurfaceDecomposition oceanDecomposition{};
            const bool isWaterColumn = interpolated.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water;
            applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
                authoritativeElevation, direction, authoritativeElevationHint, interpolated, &planetSnapshot,
                isWaterColumn ? &oceanDecomposition : nullptr);
            const InitialMobileLayerSample mobileLayer = evaluateInitialMobileLayerSample(interpolated);
            const bool isWetCell =
                mobileLayer.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters;
            const double initialSkinTemperatureKelvin =
                (std::isfinite(interpolated.surfaceSkinTemperatureKelvin) &&
                 interpolated.surfaceSkinTemperatureKelvin > 0.0)
                    ? ((isWetCell && !isWaterColumn)
                           ? std::clamp(interpolated.surfaceSkinTemperatureKelvin, 1.0, mobileLayer.temperatureKelvin)
                           : interpolated.surfaceSkinTemperatureKelvin)
                    : mobileLayer.temperatureKelvin;

            const double overlayElevationMeters = interpolated.elevationMeters;
            glm::vec3 overlayAlbedoRgb = interpolated.matteAlbedoRgb;
            if (isWaterColumn && isWetCell) {
                overlayAlbedoRgb = surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(
                    oceanDecomposition.dryBedAlbedoRgb, oceanDecomposition.effectiveWaterDepthMeters,
                    static_cast<double>(oceanDecomposition.seabedWetnessFraction));
            }
            overlayOut.surfaceElevationMeters[index] = overlayElevationMeters;
            overlayOut.temperatureKelvin[index] = static_cast<float>(initialSkinTemperatureKelvin);
            overlayOut.liquidMassFraction[index] =
                isWetCell ? static_cast<float>(mobileLayer.liquidMassFraction) : 0.0f;
            overlayOut.mobileDepthMeters[index] = isWetCell ? static_cast<float>(mobileLayer.mobileDepthMeters) : 0.0f;
            overlayOut.matteAlbedoRgb[index] = overlayAlbedoRgb;
        }
    }
    return true;
}

} // namespace

bool populateNeighborhoodBaseOverlay(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler, core::WorkQueue* workQueue,
    std::stop_token cancellation) {
    if (cancellation.stop_requested()) {
        patch.neighborhoodBaseOverlay = {};
        return false;
    }
    if (planetSnapshot.surfaceGrid() == nullptr || !(patch.planetRadiusMeters > 0.0)) {
        return false;
    }

    const std::uint32_t snapshotSide = defaultLocalFlowSnapshotGridSideCells;
    const double spacing = patch.cellSpacingMeters;
    const double halfExtent = 0.5 * static_cast<double>(snapshotSide) * spacing;
    const std::size_t cellCount = static_cast<std::size_t>(snapshotSide) * static_cast<std::size_t>(snapshotSide);

    auto& overlay = patch.neighborhoodBaseOverlay;
    overlay.gridSideCells = snapshotSide;
    overlay.cellSpacingMeters = spacing;
    overlay.surfaceElevationMeters.resize(cellCount);
    overlay.temperatureKelvin.resize(cellCount);
    overlay.liquidMassFraction.resize(cellCount);
    overlay.mobileDepthMeters.resize(cellCount);
    overlay.matteAlbedoRgb.resize(cellCount);

    surfaceExplorer::UnifiedAuthoritativeElevationSampler ownedElevationSampler{};
    const auto& authoritativeElevation =
        sharedElevationSampler != nullptr
            ? *sharedElevationSampler
            : (ownedElevationSampler = surfaceExplorer::UnifiedAuthoritativeElevationSampler::create(planetSnapshot));

    const std::size_t stripCount =
        (snapshotSide + baseOverlayParallelRowsPerStrip - 1U) / baseOverlayParallelRowsPerStrip;
    if (workQueue == nullptr || workQueue->threadCount() <= 1U || stripCount <= 1U) {
        if (!populateNeighborhoodBaseOverlayRowRange(patch, planetSnapshot, authoritativeElevation, columnCache,
                                                     snapshotSide, spacing, halfExtent, 0U, snapshotSide, overlay,
                                                     cancellation)) {
            overlay = {};
            return false;
        }
        return true;
    }

    std::vector<std::uint8_t> stripSucceeded(stripCount, 0U);
    workQueue->runBatch(stripCount, [&](std::size_t stripIndex) {
        if (cancellation.stop_requested()) {
            return;
        }
        const std::uint32_t beginRow = static_cast<std::uint32_t>(stripIndex * baseOverlayParallelRowsPerStrip);
        const std::uint32_t endRow = std::min(snapshotSide, beginRow + baseOverlayParallelRowsPerStrip);
        std::map<std::uint32_t, AuthoritativeFlowColumnData> localColumnCache = columnCache;
        stripSucceeded[stripIndex] = populateNeighborhoodBaseOverlayRowRange(
                                         patch, planetSnapshot, authoritativeElevation, localColumnCache, snapshotSide,
                                         spacing, halfExtent, beginRow, endRow, overlay, cancellation)
                                         ? 1U
                                         : 0U;
    });
    for (const std::uint8_t succeeded : stripSucceeded) {
        if (succeeded == 0U) {
            overlay = {};
            return false;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch

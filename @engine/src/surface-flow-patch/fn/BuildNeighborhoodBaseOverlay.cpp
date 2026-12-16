#include "surface-flow-patch/fn/BuildNeighborhoodBaseOverlay.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {

bool populateNeighborhoodBaseOverlay(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler* sharedElevationSampler) {
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->grid ||
        !(patch.planetRadiusMeters > 0.0)) {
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
    std::uint32_t hint = std::numeric_limits<std::uint32_t>::max();
    std::uint32_t authoritativeElevationHint = std::numeric_limits<std::uint32_t>::max();
    for (std::uint32_t row = 0U; row < snapshotSide; ++row) {
        const double localSouth = (static_cast<double>(row) + 0.5) * spacing - halfExtent;
        for (std::uint32_t column = 0U; column < snapshotSide; ++column) {
            const double localEast = (static_cast<double>(column) + 0.5) * spacing - halfExtent;
            const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
            const glm::dvec3 direction =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                               patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));

            AuthoritativeFlowColumnData interpolated =
                sampleAuthoritativeFlowColumnAtDirection(planetSnapshot, direction, hint, columnCache);
            if (!interpolated.valid) {
                overlay = {};
                return false;
            }
            if (authoritativeElevation.active) {
                double authoritativeSkinKelvin = 0.0;
                glm::vec3 authoritativeAlbedoRgb{};
                interpolated.elevationMeters = authoritativeElevation.sampleElevationMeters(
                    direction, authoritativeElevationHint, &authoritativeSkinKelvin, &authoritativeAlbedoRgb);
                if (std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin > 0.0) {
                    interpolated.surfaceSkinTemperatureKelvin = authoritativeSkinKelvin;
                }
                interpolated.matteAlbedoRgb = authoritativeAlbedoRgb;
            }
            const InitialMobileLayerSample mobileLayer = evaluateInitialMobileLayerSample(interpolated);
            const double initialSkinTemperatureKelvin =
                (std::isfinite(interpolated.surfaceSkinTemperatureKelvin) &&
                 interpolated.surfaceSkinTemperatureKelvin > 0.0)
                    ? std::clamp(interpolated.surfaceSkinTemperatureKelvin, 1.0, mobileLayer.temperatureKelvin)
                    : mobileLayer.temperatureKelvin;

            overlay.surfaceElevationMeters[index] = interpolated.elevationMeters;
            overlay.temperatureKelvin[index] = static_cast<float>(initialSkinTemperatureKelvin);
            overlay.liquidMassFraction[index] = static_cast<float>(mobileLayer.liquidMassFraction);
            overlay.mobileDepthMeters[index] = static_cast<float>(mobileLayer.mobileDepthMeters);
            overlay.matteAlbedoRgb[index] = interpolated.matteAlbedoRgb;
        }
    }
    return true;
}

} // namespace derivean::engine::surfaceFlowPatch

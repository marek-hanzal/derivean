#include "planet-surface-teleport/service/SurfaceTeleport.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <glm/geometric.hpp>
#include <glm/matrix.hpp>
#include <utility>

namespace derivean::application {

using namespace engine::surfaceExplorer;

namespace {

bool sameTeleportSite(const SurfaceRelief& presented, const SurfaceRelief& current, const SurfaceExplorer& destination,
                      double radiusMeters) noexcept {
    if (current.revision < presented.revision || !hasDetailedTerrain(&presented) || !hasDetailedTerrain(&current) ||
        !hasValidPlanetarySurfaceRelief(*presented.planetaryCells) ||
        !hasValidPlanetarySurfaceRelief(*current.planetaryCells) ||
        presented.planetaryCells->grid != current.planetaryCells->grid) {
        return false;
    }

    // A wall hit can resolve to either side of a voxel cut. Compare both sides, including corners,
    // floors and ceilings, on the same lattice that will support the player.
    auto sample = destination;
    alignTerrainChart(sample, radiusMeters);
    const auto center = sample.chartMeters;
    for (int south = -1; south <= 1; ++south) {
        for (int east = -1; east <= 1; ++east) {
            sample.chartMeters = center + glm::dvec2(east, south) * surfaceVoxelHeightMeters;
            const auto direction = surfaceGroundDirection(sample, radiusMeters);
            if (sampleSurfaceVoxelColumn(presented, direction) != sampleSurfaceVoxelColumn(current, direction)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool SurfaceTeleport::initialize(const render::device::GraphicsDevice& graphicsDevice) {
    return picker_.initialize(graphicsDevice);
}

void SurfaceTeleport::rememberPresentedDepth(SDL_GPUTexture* depth, glm::uvec2 sizePixels,
                                             const render::world::SurfaceDepthProjection& projection,
                                             const SurfaceExplorer& explorer, double radiusMeters,
                                             std::uint64_t worldRunIdentifier,
                                             const std::shared_ptr<const SurfaceRelief>& relief) noexcept {
    presentedDepth_ = depth;
    sizePixels_ = sizePixels;
    presentedWorldRunIdentifier_ = worldRunIdentifier;
    presentedRelief_ = relief;
    const auto eyeFromCenter = projection.eyeMeters + glm::dvec3(0.0, radiusMeters, 0.0);
    cameraRelativeToPlanet_ = glm::dmat4{
        glm::dvec4(explorer.east, 0.0),
        glm::dvec4(explorer.up, 0.0),
        glm::dvec4(explorer.south, 0.0),
        glm::dvec4(surfaceDirectionToWorld(explorer, eyeFromCenter), 1.0),
    };
    cameraRelativeViewProjection_ = projection.cameraRelativeViewProjection;
}

void SurfaceTeleport::request() {
    if (!presentedDepth_ || !presentedRelief_ || pending()) {
        return;
    }
    const auto planetFromClip = cameraRelativeToPlanet_ * glm::inverse(glm::dmat4(cameraRelativeViewProjection_));
    if (picker_.submit({presentedDepth_, sizePixels_, planetFromClip}, {0.5f, 0.5f})) {
        requestedWorldRunIdentifier_ = presentedWorldRunIdentifier_;
        requestedRelief_ = presentedRelief_;
    }
}

void SurfaceTeleport::cancel() noexcept {
    presentedDepth_ = nullptr;
    presentedRelief_.reset();
    requestedRelief_.reset();
}

bool SurfaceTeleport::applyCompleted(SurfaceExplorer& explorer, double radiusMeters,
                                     std::uint64_t currentWorldRunIdentifier, const SurfaceRelief& currentRelief) {
    const auto result = picker_.poll();
    if (!result) {
        return false;
    }
    const auto requested = std::move(requestedRelief_);
    if (!requested || !result->position || currentWorldRunIdentifier != requestedWorldRunIdentifier_) {
        return false;
    }
    auto destination = relocateSurfaceExplorer(explorer, glm::normalize(*result->position), radiusMeters);
    if (currentRelief.revision != requested->revision &&
        !sameTeleportSite(*requested, currentRelief, destination, radiusMeters)) {
        return false;
    }
    // Only the direction survives the pick. Player placement resolves support on the current terrain.
    destination.yawRadians = explorer.yawRadians;
    destination.pitchRadians = explorer.pitchRadians;
    destination.flying = explorer.flying;
    explorer = destination;
    return true;
}

} // namespace derivean::application

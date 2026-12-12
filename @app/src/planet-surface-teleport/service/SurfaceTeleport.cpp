#include "planet-surface-teleport/service/SurfaceTeleport.hpp"

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <glm/geometric.hpp>
#include <glm/matrix.hpp>
#include <utility>

namespace derivean::application {

using namespace engine::surfaceExplorer;

bool SurfaceTeleport::initialize(const render::device::GraphicsDevice& graphicsDevice) {
    return picker_.initialize(graphicsDevice);
}

void SurfaceTeleport::rememberPresentedDepth(SDL_GPUTexture* depth, glm::uvec2 sizePixels,
                                             const render::world::SurfaceDepthProjection& projection,
                                             const SurfaceExplorer& explorer, double radiusMeters,
                                             std::uint64_t worldRunIdentifier, std::uint64_t reliefRevision) noexcept {
    presentedDepth_ = depth;
    sizePixels_ = sizePixels;
    presentedWorldRunIdentifier_ = worldRunIdentifier;
    presentedReliefRevision_ = reliefRevision;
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
    if (!presentedDepth_ || awaitingDestination_) {
        return;
    }
    const auto planetFromClip = cameraRelativeToPlanet_ * glm::inverse(glm::dmat4(cameraRelativeViewProjection_));
    requestedWorldRunIdentifier_ = presentedWorldRunIdentifier_;
    requestedReliefRevision_ = presentedReliefRevision_;
    awaitingDestination_ = picker_.submit({presentedDepth_, sizePixels_, planetFromClip}, {0.5f, 0.5f});
}

void SurfaceTeleport::cancel() noexcept {
    presentedDepth_ = nullptr;
    awaitingDestination_ = false;
}

bool SurfaceTeleport::applyCompleted(SurfaceExplorer& explorer, double radiusMeters,
                                     std::uint64_t currentWorldRunIdentifier, std::uint64_t currentReliefRevision) {
    const auto result = picker_.poll();
    if (!result || !std::exchange(awaitingDestination_, false) || !result->position) {
        return false;
    }
    if (currentWorldRunIdentifier != requestedWorldRunIdentifier_ ||
        currentReliefRevision != requestedReliefRevision_) {
        return false;
    }
    auto destination = relocateSurfaceExplorer(explorer, glm::normalize(*result->position), radiusMeters);
    destination.yawRadians = explorer.yawRadians;
    destination.pitchRadians = explorer.pitchRadians;
    destination.flying = explorer.flying;
    explorer = destination;
    return true;
}

} // namespace derivean::application

#include "free-surface-lab-view/fn/MakeFreeSurfaceLabCamera.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application::freeSurfaceLab {

engine::surfaceExplorer::SurfaceExplorer makeFreeSurfaceLabCamera() {
    using namespace engine::surfaceExplorer;
    SurfaceExplorer camera;
    // Keep the whole cutaway visible from a slight angle above and to the side.
    camera.chartMeters = {0.18 * channelHalfLengthMeters, 1.4 * channelHalfLengthMeters};
    camera.altitudeMeters = 0.68 * channelHalfLengthMeters - eyeHeightMeters;
    camera.yawRadians = std::atan2(-camera.chartMeters.x, camera.chartMeters.y);
    camera.pitchRadians = std::atan2(channelGeometry.referenceDepthMeters - camera.altitudeMeters - eyeHeightMeters,
        glm::length(camera.chartMeters));
    return camera;
}

} // namespace derivean::application::freeSurfaceLab

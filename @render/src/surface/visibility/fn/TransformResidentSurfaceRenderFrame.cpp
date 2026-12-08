#include "surface/visibility/fn/TransformResidentSurfaceRenderFrame.hpp"
#include <cmath>

namespace derivean::render::world {

ResidentSurfaceRenderFrame transformResidentSurfaceRenderFrame(
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    bool isOrbitalGlobe
) noexcept {
    // Unified coordinate transform for deferred surface-shift frames (#127 P2):
    // When moveSurfaceCameraAndReanchor advances worldState.surfaceAnchor and cameraPositionMeters
    // by (+shiftEast, +shiftNorth) before the GPU surface shift commits to VRAM, the resident GPU
    // surface buffer and domain shift remainders remain in the previous anchor frame where any
    // physical world point satisfies pResident = pAnchor + (+shiftEast, 0, -shiftNorth). Transforming
    // camera position, view-projection matrix, frustum planes, CSM shadow cascades, fragment shading,
    // and world-locked grain origin together guarantees rendered terrain geometry, shadows, grain,
    // and submergence optics share one authoritative frame while horizon globe stays in the new anchor.
    const bool hasPendingSurfaceShift =
        !isOrbitalGlobe &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const double pendingSurfaceShiftEastMeters =
        hasPendingSurfaceShift ? worldState.pendingGpuShiftEastMeters : 0.0;
    const double pendingSurfaceShiftNorthMeters =
        hasPendingSurfaceShift ? worldState.pendingGpuShiftNorthMeters : 0.0;
    const glm::vec3 residentSurfaceCameraPositionMeters = hasPendingSurfaceShift
        ? (cameraPositionMeters +
           glm::vec3{
               static_cast<float>(pendingSurfaceShiftEastMeters),
               0.0f,
               static_cast<float>(-pendingSurfaceShiftNorthMeters),
           })
        : cameraPositionMeters;
    glm::mat4 residentSurfaceViewProjectionMatrix = viewProjectionMatrix;
    if (hasPendingSurfaceShift) {
        // Right-multiplying column-major VP by T(-shiftEast, 0, +shiftNorth) modifies only column 3
        // (8 FP64 FMAs instead of a full 64-FMA matrix product).
        const glm::dvec4 translatedColumn3 =
            glm::dvec4(viewProjectionMatrix[3]) +
            glm::dvec4(viewProjectionMatrix[0]) * (-pendingSurfaceShiftEastMeters) +
            glm::dvec4(viewProjectionMatrix[2]) * pendingSurfaceShiftNorthMeters;
        residentSurfaceViewProjectionMatrix[3] = glm::vec4(translatedColumn3);
    }
    const double residentGrainOriginEastMeters =
        worldState.surfaceAnchor.grainOriginEastMeters - pendingSurfaceShiftEastMeters;
    const double residentGrainOriginNorthMeters =
        worldState.surfaceAnchor.grainOriginNorthMeters - pendingSurfaceShiftNorthMeters;
    return {
        hasPendingSurfaceShift, pendingSurfaceShiftEastMeters, pendingSurfaceShiftNorthMeters,
        residentSurfaceCameraPositionMeters, residentSurfaceViewProjectionMatrix,
        residentGrainOriginEastMeters, residentGrainOriginNorthMeters,
    };
}

} // namespace derivean::render::world

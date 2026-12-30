#pragma once

#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-player-collision/schema/SurfacePlayerCollisionResult.hpp"

#include <cstdint>
#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// Owns the Jolt CharacterVirtual cylinder and either the GPU-downloaded 288 KiB local signed-distance Surface Nets
// collision mesh or the 2.5D SurfaceRelief fallback collision patch (headless/non-GPU runs only).
class SurfacePlayerCollision {
  public:
    SurfacePlayerCollision();
    ~SurfacePlayerCollision();
    SurfacePlayerCollision(const SurfacePlayerCollision&) = delete;
    SurfacePlayerCollision& operator=(const SurfacePlayerCollision&) = delete;

    void invalidateTerrain() noexcept;
    void setAuthoritativeGpuCollisionMode(bool enabled) noexcept;
    [[nodiscard]] bool authoritativeGpuCollisionMode() const noexcept;
    void setLocalSignedDistanceField(std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept;
    [[nodiscard]] std::shared_ptr<const LocalSignedDistanceCollisionField> localSignedDistanceField() const noexcept;
    void deactivateVolumetricTerrainCollision() noexcept;
    [[nodiscard]] bool hasActiveVolumetricTerrainCollision() const noexcept;
    [[nodiscard]] std::uint64_t terrainRebuildCount() const noexcept;
    [[nodiscard]] SurfacePlayerCollisionResult move(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::dvec3 feetMeters,
                                                    glm::dvec3 horizontalMetersPerSecond,
                                                    double flightPitchMetersPerSecond, double verticalMetersPerSecond,
                                                    bool jumping, double gravityMetersPerSecondSquared, double seconds,
                                                    core::WorkQueue* workQueue = nullptr);

  private:
    struct Resources;
    std::unique_ptr<Resources> resources_;
};

} // namespace derivean::engine::surfaceExplorer

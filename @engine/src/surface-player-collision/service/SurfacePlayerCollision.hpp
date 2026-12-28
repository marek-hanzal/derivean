#pragma once

#include "surface-player-collision/schema/SurfacePlayerCollisionResult.hpp"

#include <cstdint>
#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// Owns the Jolt CharacterVirtual cylinder and the streamed patch or 3D volumetric brick collision geometry.
class SurfacePlayerCollision {
  public:
    SurfacePlayerCollision();
    ~SurfacePlayerCollision();
    SurfacePlayerCollision(const SurfacePlayerCollision&) = delete;
    SurfacePlayerCollision& operator=(const SurfacePlayerCollision&) = delete;

    void invalidateTerrain() noexcept;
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

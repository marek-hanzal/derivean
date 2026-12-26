#pragma once

#include "surface-player-collision/schema/SurfacePlayerCollisionResult.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

// Owns the Jolt CharacterVirtual cylinder and the streamed patch of continuous heightfield collision geometry.
class SurfacePlayerCollision {
  public:
    SurfacePlayerCollision();
    ~SurfacePlayerCollision();
    SurfacePlayerCollision(const SurfacePlayerCollision&) = delete;
    SurfacePlayerCollision& operator=(const SurfacePlayerCollision&) = delete;

    void invalidateTerrain() noexcept;
    [[nodiscard]] std::uint64_t terrainRebuildCount() const noexcept;
    [[nodiscard]] bool hasActiveRockFormationCollision() const noexcept;
    [[nodiscard]] bool hasActiveSurfaceClutterCollision() const noexcept;
    [[nodiscard]] SurfacePlayerCollisionResult move(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::dvec3 feetMeters,
                                                    glm::dvec3 horizontalMetersPerSecond,
                                                    double flightPitchMetersPerSecond, double verticalMetersPerSecond,
                                                    bool jumping, double gravityMetersPerSecondSquared, double seconds);

  private:
    struct Resources;
    std::unique_ptr<Resources> resources_;
};

} // namespace derivean::engine::surfaceExplorer

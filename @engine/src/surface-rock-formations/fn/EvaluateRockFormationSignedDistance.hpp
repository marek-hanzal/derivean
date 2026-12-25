#pragma once

#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <array>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceRockFormations {

// Column-hoisted 2D state evaluated once per (chartEast, chartSouth) column and reused across all vertical Y slices
// during 3D corner sampling for bit-exact parity at ~15x lower cost.
struct PreparedSandstonePillarColumn {
    double localStrikeMeters = 0.0;
    double localCrossMeters = 0.0;
    double pillarHeightMeters = 0.0;
    double capHalfStrikeMeters = 0.0;
    double capHalfCrossMeters = 0.0;
    double waistHalfStrikeMeters = 0.0;
    double horizontalLowerBoundMeters = 100.0;
    double sinBeddingPhaseOne = 0.0;
    double cosBeddingPhaseOne = 1.0;
    double sinBeddingPhaseTwo = 0.0;
    double cosBeddingPhaseTwo = 1.0;
    double bridgeLocalCrossMeters = 0.0;
    double bridgeTopMeters = 0.0;
    double bridgeArchCrownMeters = 0.0;
    bool hasBridge = false;
};

struct PreparedRockFormationColumn {
    glm::dvec2 chartPositionMeters{};
    double basalFloorElevationMeters = 0.0;
    RockFormationProvinceWeights provinceWeights{};
    glm::dvec2 strikeAxisChart{1.0, 0.0};
    std::uint64_t planetSeed = 0U;
    double sandstoneOverhangGate = 0.0;
    bool sandstoneActive = false;
    bool karstActive = false;
    bool seaCliffActive = false;
    std::array<PreparedSandstonePillarColumn, 4U> sandstonePillars{};
};

[[nodiscard]] PreparedRockFormationColumn prepareRockFormationColumn(
    glm::dvec2 chartPositionMeters, double basalFloorElevationMeters,
    const RockFormationProvinceWeights& provinceWeights, glm::dvec2 strikeAxisChart, std::uint64_t planetSeed) noexcept;

[[nodiscard]] double evaluatePreparedRockFormationColumnSignedDistanceMeters(const PreparedRockFormationColumn& column,
                                                                             double elevationMeters) noexcept;

// Evaluates the prepared column with a small local chart offset (for fast 1-prepare central-difference normals).
[[nodiscard]] double evaluatePreparedRockFormationColumnOffsetDistanceMeters(const PreparedRockFormationColumn& column,
                                                                             glm::dvec3 chartOffsetMeters,
                                                                             double floorElevationOffsetMeters,
                                                                             double baseElevationMeters) noexcept;

// Evaluates the outward unit gradient normal directly from a prepared column using optional local basal floor slope.
[[nodiscard]] glm::dvec3 evaluatePreparedRockFormationColumnUnitNormal(const PreparedRockFormationColumn& column,
                                                                       double baseElevationMeters,
                                                                       double floorSlopeEast = 0.0,
                                                                       double floorSlopeSouth = 0.0) noexcept;

// Evaluates the continuous multi-valued 3D signed distance field (< 0.0 solid rock, > 0.0 air) for sandstone rock
// cities, humid karst towers/arches, and wave-cut sea-cliff notches/arches seated onto basalFloorElevationMeters.
[[nodiscard]] double evaluateRockFormationSignedDistanceMeters(glm::dvec3 chartPositionMeters,
                                                               double basalFloorElevationMeters,
                                                               const RockFormationProvinceWeights& provinceWeights,
                                                               glm::dvec2 strikeAxisChart,
                                                               std::uint64_t planetSeed) noexcept;

// Evaluates the outward unit gradient normal via central differences (epsilon = 0.08 m) for Hermite dual contouring.
[[nodiscard]] glm::dvec3 evaluateRockFormationSignedDistanceNormal(glm::dvec3 chartPositionMeters,
                                                                   double basalFloorElevationMeters,
                                                                   const RockFormationProvinceWeights& provinceWeights,
                                                                   glm::dvec2 strikeAxisChart,
                                                                   std::uint64_t planetSeed) noexcept;

// Fast maximum solid rock elevation at (chartEast, chartSouth) for SurfaceLightingClipmap Ring 0/1 shadow casting.
[[nodiscard]] double evaluateRockFormationTopEnvelopeMeters(glm::dvec2 chartPositionMeters,
                                                            double basalFloorElevationMeters,
                                                            const RockFormationProvinceWeights& provinceWeights,
                                                            glm::dvec2 strikeAxisChart,
                                                            std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::surfaceRockFormations

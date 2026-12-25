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
    double roofElevationMeters = 0.0;
    double pillarHeightMeters = 0.0;
    double capHalfStrikeMeters = 0.0;
    double capHalfCrossMeters = 0.0;
    double waistHalfStrikeMeters = 0.0;
    double cornerRadiusMeters = 0.55;
    double horizontalLowerBoundMeters = 100.0;
    double sineBeddingPhaseOne = 0.0;
    double cosineBeddingPhaseOne = 1.0;
    double sineBeddingPhaseTwo = 0.0;
    double cosineBeddingPhaseTwo = 1.0;
    double lobeAmplitudeTwoMeters = 0.0;
    double cosineLobePhaseTwo = 1.0;
    double sineLobePhaseTwo = 0.0;
    double lobeAmplitudeFourMeters = 0.0;
    double cosineLobePhaseFour = 1.0;
    double sineLobePhaseFour = 0.0;
    double overhangStrength = 0.0;
};

struct PreparedSandstoneBridgeColumn {
    double localAlongMeters = 0.0;
    double localAcrossMeters = 0.0;
    glm::dvec2 spanAxisChart{1.0, 0.0};
    double halfLengthMeters = 0.0;
    double halfWidthMeters = 0.0;
    double deckElevationMeters = 0.0;
    double archBaseElevationMeters = 0.0;
    double horizontalLowerBoundMeters = 100.0;
};

struct PreparedRockFormationColumn {
    glm::dvec2 chartPositionMeters{};
    double basalFloorElevationMeters = 0.0;
    RockFormationProvinceWeights provinceWeights{};
    glm::dvec2 strikeAxisChart{1.0, 0.0};
    std::uint64_t planetSeed = 0U;
    bool sandstoneActive = false;
    bool karstActive = false;
    bool seaCliffActive = false;
    std::uint32_t sandstonePillarCount = 0U;
    std::uint32_t sandstoneBridgeCount = 0U;
    double minimumSandstoneHorizontalBoundMeters = 100.0;
    std::array<PreparedSandstonePillarColumn, 4U> sandstonePillars{};
    std::array<PreparedSandstoneBridgeColumn, 2U> sandstoneBridges{};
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

// Evaluates the continuous multi-valued 3D signed distance field (< 0.0 solid rock, > 0.0 air) for sandstone rock
// cities, humid karst towers/arches, and wave-cut sea-cliff notches/arches seated onto basalFloorElevationMeters.
[[nodiscard]] double evaluateRockFormationSignedDistanceMeters(glm::dvec3 chartPositionMeters,
                                                               double basalFloorElevationMeters,
                                                               const RockFormationProvinceWeights& provinceWeights,
                                                               glm::dvec2 strikeAxisChart,
                                                               std::uint64_t planetSeed) noexcept;

// Conservative maximum solid rock elevation at (chartEast, chartSouth) for SurfaceLightingClipmap Ring 0 shadows.
[[nodiscard]] double evaluateRockFormationTopEnvelopeMeters(glm::dvec2 chartPositionMeters,
                                                            double basalFloorElevationMeters,
                                                            const RockFormationProvinceWeights& provinceWeights,
                                                            glm::dvec2 strikeAxisChart,
                                                            std::uint64_t planetSeed) noexcept;

} // namespace derivean::engine::surfaceRockFormations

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
    double cornerRadiusMeters = 0.10;
    double horizontalLowerBoundMeters = 100.0;
    double beddingPhaseMeters = 0.0;
    double firstDiagonalCosine = 0.7071067811865475;
    double firstDiagonalSine = 0.7071067811865475;
    double firstDiagonalFraction = 0.90;
    double secondDiagonalCosine = -0.7071067811865475;
    double secondDiagonalSine = 0.7071067811865475;
    double secondDiagonalFraction = 0.90;
    double overhangStrength = 0.0;
    std::uint64_t cellSeed = 0U;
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

struct PreparedRockFormationLatticeCell {
    std::uint64_t cellHash = 0U;
    double localStrikeMeters = 0.0;
    double localCrossMeters = 0.0;
};

struct PreparedRockFormationLatticeCells {
    std::array<PreparedRockFormationLatticeCell, 9U> cells{};
    std::uint8_t count = 0U;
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
    bool alpineCragActive = false;
    bool escarpmentLedgeActive = false;
    bool bedrockOutcropTorActive = false;
    std::uint32_t sandstonePillarCount = 0U;
    std::uint32_t sandstoneBridgeCount = 0U;
    double minimumSandstoneHorizontalBoundMeters = 100.0;
    std::array<PreparedSandstonePillarColumn, 4U> sandstonePillars{};
    std::array<PreparedSandstoneBridgeColumn, 2U> sandstoneBridges{};
    PreparedRockFormationLatticeCells karstCells{};
    PreparedRockFormationLatticeCells alpineCragCells{};
    PreparedRockFormationLatticeCells escarpmentLedgeCells{};
    PreparedRockFormationLatticeCells bedrockOutcropTorCells{};

    [[nodiscard]] bool hasAnyActiveRegime() const noexcept {
        return sandstoneActive || karstActive || seaCliffActive || alpineCragActive || escarpmentLedgeActive ||
               bedrockOutcropTorActive;
    }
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

// Evaluates the continuous multi-valued 3D signed distance field (< 0.0 solid rock, > 0.0 air) across all active
// rock-formation regimes seated onto basalFloorElevationMeters with deep basal burial.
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

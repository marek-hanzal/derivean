#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::regionalCrustCascade {

struct CubeSphereCellGeometry {
    core::Vector3Double unitDirection{1.0, 0.0, 0.0};
    core::Vector3Double tangentUnitU{0.0, 1.0, 0.0};
    core::Vector3Double tangentUnitV{0.0, 0.0, 1.0};
    double spacingMetersU = targetStageACellSpacingMeters;
    double spacingMetersV = targetStageACellSpacingMeters;
};

[[nodiscard]] inline std::uint32_t computeStageAGridResolution(double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 1'000.0);
    const double faceArcMeters = 0.5 * std::numbers::pi * safeRadius;
    const double rawTiles = std::round(faceArcMeters / targetStageACoreWidthMeters);
    return static_cast<std::uint32_t>(std::clamp(rawTiles, 4.0, 4'096.0));
}

[[nodiscard]] inline std::uint32_t computeStageBGridResolution(double planetRadiusMeters) noexcept {
    return computeStageAGridResolution(planetRadiusMeters) * stageBSubdivisionsPerStageA;
}

[[nodiscard]] inline std::uint32_t computeStageCGridResolution(double planetRadiusMeters) noexcept {
    return computeStageBGridResolution(planetRadiusMeters) * stageCSubdivisionsPerStageB;
}

[[nodiscard]] inline std::uint32_t computeStageGridResolution(RegionalCrustTileStage stage,
                                                              double planetRadiusMeters) noexcept {
    if (stage == RegionalCrustTileStage::StageCOutcrop) {
        return computeStageCGridResolution(planetRadiusMeters);
    }
    if (stage == RegionalCrustTileStage::StageBMicro) {
        return computeStageBGridResolution(planetRadiusMeters);
    }
    return computeStageAGridResolution(planetRadiusMeters);
}

[[nodiscard]] inline double computeTileCellCoordinate(std::uint32_t tileIndex, std::uint32_t gridResolution,
                                                      std::uint32_t localIndex) noexcept {
    const double inverseResolution = 1.0 / static_cast<double>(gridResolution);
    const double coreOffset = (static_cast<double>(localIndex) - static_cast<double>(regionalTileHaloCells) + 0.5) /
                              static_cast<double>(regionalTileCoreSideCells);
    return -1.0 + 2.0 * (static_cast<double>(tileIndex) + coreOffset) * inverseResolution;
}

struct TileAxisTangents {
    std::array<double, regionalTileTotalSideCells> tangentU{};
    std::array<double, regionalTileTotalSideCells> derivativeU{};
    std::array<double, regionalTileTotalSideCells> tangentV{};
    std::array<double, regionalTileTotalSideCells> derivativeV{};
};

[[nodiscard]] inline TileAxisTangents precomputeTileAxisTangents(std::uint32_t tileX, std::uint32_t tileY,
                                                                 std::uint32_t gridResolution) noexcept {
    TileAxisTangents tangents{};
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    for (std::uint32_t index = 0U; index < regionalTileTotalSideCells; ++index) {
        const double coordinateU = computeTileCellCoordinate(tileX, gridResolution, index);
        const double coordinateV = computeTileCellCoordinate(tileY, gridResolution, index);
        tangents.tangentU[index] = std::tan(quarterPi * coordinateU);
        tangents.derivativeU[index] = quarterPi * (1.0 + tangents.tangentU[index] * tangents.tangentU[index]);
        tangents.tangentV[index] = std::tan(quarterPi * coordinateV);
        tangents.derivativeV[index] = quarterPi * (1.0 + tangents.tangentV[index] * tangents.tangentV[index]);
    }
    return tangents;
}

// Analytical equal-angle cube-sphere direction, orthonormalized tangent directions, and exact arc-length spacings in SI
// meters from precomputed 1D tan(pi/4 * u) and derivative values (eliminating 184k per-cell std::tan calls).
[[nodiscard]] inline CubeSphereCellGeometry computeCubeSphereCellGeometryFromTangents(
    std::uint8_t faceIndex, double tangentA, double derivativeA, double tangentB, double derivativeB,
    double coordinateStep, double planetRadiusMeters) noexcept {
    core::Vector3Double rawPoint{};
    core::Vector3Double derivativePointA{};
    core::Vector3Double derivativePointB{};
    switch (faceIndex) {
    case 0U:
        rawPoint = {1.0, tangentA, tangentB};
        derivativePointA = {0.0, derivativeA, 0.0};
        derivativePointB = {0.0, 0.0, derivativeB};
        break;
    case 1U:
        rawPoint = {-1.0, tangentA, tangentB};
        derivativePointA = {0.0, derivativeA, 0.0};
        derivativePointB = {0.0, 0.0, derivativeB};
        break;
    case 2U:
        rawPoint = {tangentB, 1.0, tangentA};
        derivativePointA = {0.0, 0.0, derivativeA};
        derivativePointB = {derivativeB, 0.0, 0.0};
        break;
    case 3U:
        rawPoint = {tangentB, -1.0, tangentA};
        derivativePointA = {0.0, 0.0, derivativeA};
        derivativePointB = {derivativeB, 0.0, 0.0};
        break;
    case 4U:
        rawPoint = {tangentA, tangentB, 1.0};
        derivativePointA = {derivativeA, 0.0, 0.0};
        derivativePointB = {0.0, derivativeB, 0.0};
        break;
    default:
        rawPoint = {tangentA, tangentB, -1.0};
        derivativePointA = {derivativeA, 0.0, 0.0};
        derivativePointB = {0.0, derivativeB, 0.0};
        break;
    }

    const double lengthSquared = core::computeDotProduct(rawPoint, rawPoint);
    const double inverseLength = 1.0 / std::sqrt(lengthSquared);
    const core::Vector3Double unitDirection = core::scaleVector(rawPoint, inverseLength);

    const double dotU = core::computeDotProduct(unitDirection, derivativePointA);
    const double dotV = core::computeDotProduct(unitDirection, derivativePointB);
    const core::Vector3Double derivativeUnitU = core::scaleVector(
        core::subtractVectors(derivativePointA, core::scaleVector(unitDirection, dotU)), inverseLength);
    const core::Vector3Double derivativeUnitV = core::scaleVector(
        core::subtractVectors(derivativePointB, core::scaleVector(unitDirection, dotV)), inverseLength);

    const double normU = std::max(core::computeVectorLength(derivativeUnitU), 1.0e-12);
    const double normV = std::max(core::computeVectorLength(derivativeUnitV), 1.0e-12);
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    return CubeSphereCellGeometry{
        .unitDirection = unitDirection,
        .tangentUnitU = core::scaleVector(derivativeUnitU, 1.0 / normU),
        .tangentUnitV = core::scaleVector(derivativeUnitV, 1.0 / normV),
        .spacingMetersU = safeRadius * normU * coordinateStep,
        .spacingMetersV = safeRadius * normV * coordinateStep,
    };
}

[[nodiscard]] inline CubeSphereCellGeometry computeCubeSphereCellGeometry(std::uint8_t faceIndex, double coordinateU,
                                                                          double coordinateV, double coordinateStep,
                                                                          double planetRadiusMeters) noexcept {
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    const double tangentA = std::tan(quarterPi * coordinateU);
    const double tangentB = std::tan(quarterPi * coordinateV);
    const double derivativeA = quarterPi * (1.0 + tangentA * tangentA);
    const double derivativeB = quarterPi * (1.0 + tangentB * tangentB);
    return computeCubeSphereCellGeometryFromTangents(faceIndex, tangentA, derivativeA, tangentB, derivativeB,
                                                     coordinateStep, planetRadiusMeters);
}

// Projects any unit direction onto a specified cube face's extended (u, v) coordinates (allowing |u|, |v| > 1 inside
// neighbor tile halos). Returns false if the direction lies in the opposite hemisphere of that face.
[[nodiscard]] inline bool projectUnitDirectionToFaceExtended(std::uint8_t faceIndex,
                                                             const core::Vector3Double& unitDirection,
                                                             double& coordinateUOut, double& coordinateVOut) noexcept {
    double axisComponent = 0.0;
    double numeratorA = 0.0;
    double numeratorB = 0.0;
    switch (faceIndex) {
    case 0U:
        axisComponent = unitDirection.coordinateX;
        numeratorA = unitDirection.coordinateY;
        numeratorB = unitDirection.coordinateZ;
        break;
    case 1U:
        axisComponent = -unitDirection.coordinateX;
        numeratorA = unitDirection.coordinateY;
        numeratorB = unitDirection.coordinateZ;
        break;
    case 2U:
        axisComponent = unitDirection.coordinateY;
        numeratorA = unitDirection.coordinateZ;
        numeratorB = unitDirection.coordinateX;
        break;
    case 3U:
        axisComponent = -unitDirection.coordinateY;
        numeratorA = unitDirection.coordinateZ;
        numeratorB = unitDirection.coordinateX;
        break;
    case 4U:
        axisComponent = unitDirection.coordinateZ;
        numeratorA = unitDirection.coordinateX;
        numeratorB = unitDirection.coordinateY;
        break;
    default:
        axisComponent = -unitDirection.coordinateZ;
        numeratorA = unitDirection.coordinateX;
        numeratorB = unitDirection.coordinateY;
        break;
    }
    if (!(axisComponent > 0.20)) {
        return false;
    }
    constexpr double fourOverPi = 4.0 / std::numbers::pi;
    coordinateUOut = fourOverPi * std::atan(numeratorA / axisComponent);
    coordinateVOut = fourOverPi * std::atan(numeratorB / axisComponent);
    return true;
}

} // namespace derivean::engine::regionalCrustCascade

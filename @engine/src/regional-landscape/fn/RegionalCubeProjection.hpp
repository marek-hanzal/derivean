#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::regionalLandscape {

struct RegionalCubeFaceBasis {
    glm::dvec3 normalAxis{1.0, 0.0, 0.0};
    glm::dvec3 axisU{0.0, 1.0, 0.0};
    glm::dvec3 axisV{0.0, 0.0, 1.0};
};

struct RegionalCubeFaceProjection {
    bool valid = false;
    double faceCoordinateU = 0.0;
    double faceCoordinateV = 0.0;
};

[[nodiscard]] inline std::uint32_t computeRegionalTilesPerCubeFace(double planetRadiusMeters) noexcept {
    if (!std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0)) {
        return referenceEarthTilesPerCubeFace;
    }
    const double scaledCount = std::round((planetRadiusMeters / referenceEarthRadiusMeters) *
                                          static_cast<double>(referenceEarthTilesPerCubeFace));
    const double clampedCount = std::clamp(scaledCount, static_cast<double>(minimumTilesPerCubeFace),
                                           static_cast<double>(maximumTilesPerCubeFace));
    return static_cast<std::uint32_t>(clampedCount);
}

[[nodiscard]] inline double computeApproximateRegionalNodeSpacingMeters(double planetRadiusMeters,
                                                                        std::uint32_t tilesPerCubeFace) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double totalCoreNodesPerFace =
        static_cast<double>(std::max(tilesPerCubeFace, 1U)) * static_cast<double>(regionalTileCoreCells);
    return safeRadiusMeters * (0.5 * std::numbers::pi) / totalCoreNodesPerFace;
}

// Putman & Lin (2007) / Ronchi et al. (1996) equiangular cubed-sphere basis matching GlobeCubeProjection.hpp
// (0:+X, 1:-X, 2:+Y, 3:-Y, 4:+Z, 5:-Z).
[[nodiscard]] inline RegionalCubeFaceBasis computeRegionalCubeFaceBasis(std::uint32_t cubeFaceIndex) noexcept {
    switch (cubeFaceIndex) {
    case 0U:
        return {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    case 1U:
        return {{-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    case 2U:
        return {{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}};
    case 3U:
        return {{0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}};
    case 4U:
        return {{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    default:
        return {{0.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    }
}

[[nodiscard]] inline RegionalCubeFaceProjection projectUnitDirectionToRegionalCubeFace(
    const glm::dvec3& unitDirection, std::uint32_t cubeFaceIndex) noexcept {
    const RegionalCubeFaceBasis basis = computeRegionalCubeFaceBasis(cubeFaceIndex);
    const double axisComponent = glm::dot(basis.normalAxis, unitDirection);
    if (!(axisComponent > minimumCubeFaceAxisAlignment)) {
        return {};
    }
    constexpr double fourOverPi = 4.0 / std::numbers::pi;
    return RegionalCubeFaceProjection{
        .valid = true,
        .faceCoordinateU = fourOverPi * std::atan(glm::dot(basis.axisU, unitDirection) / axisComponent),
        .faceCoordinateV = fourOverPi * std::atan(glm::dot(basis.axisV, unitDirection) / axisComponent),
    };
}

[[nodiscard]] inline glm::dvec3 regionalCubeFaceToUnitDirection(std::uint32_t cubeFaceIndex, double faceCoordinateU,
                                                                double faceCoordinateV) noexcept {
    const RegionalCubeFaceBasis basis = computeRegionalCubeFaceBasis(cubeFaceIndex);
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    const double tangentU = std::tan(faceCoordinateU * quarterPi);
    const double tangentV = std::tan(faceCoordinateV * quarterPi);
    return glm::normalize(basis.normalAxis + tangentU * basis.axisU + tangentV * basis.axisV);
}

[[nodiscard]] inline glm::dvec3 regionalTileGridNodeToUnitDirection(const RegionalLandscapeTileKey& tileKey,
                                                                    std::uint32_t tilesPerCubeFace, double localGridU,
                                                                    double localGridV) noexcept {
    const double inverseCoreCells = 1.0 / static_cast<double>(regionalTileCoreCells);
    const double inverseTilesPerFace = 1.0 / static_cast<double>(std::max(tilesPerCubeFace, 1U));
    const double continuousTileU = static_cast<double>(tileKey.tileColumn) +
                                   (localGridU - static_cast<double>(regionalTileApronCells)) * inverseCoreCells;
    const double continuousTileV = static_cast<double>(tileKey.tileRow) +
                                   (localGridV - static_cast<double>(regionalTileApronCells)) * inverseCoreCells;
    const double faceCoordinateU = 2.0 * continuousTileU * inverseTilesPerFace - 1.0;
    const double faceCoordinateV = 2.0 * continuousTileV * inverseTilesPerFace - 1.0;
    return regionalCubeFaceToUnitDirection(tileKey.cubeFaceIndex, faceCoordinateU, faceCoordinateV);
}

[[nodiscard]] inline double computeRegionalTileCenterNodeSpacingMeters(const RegionalLandscapeTileKey& tileKey,
                                                                       double planetRadiusMeters,
                                                                       std::uint32_t tilesPerCubeFace) noexcept {
    const double centerCoordinate = 0.5 * static_cast<double>(regionalTileGridSide - 1U);
    const glm::dvec3 centerDirection =
        regionalTileGridNodeToUnitDirection(tileKey, tilesPerCubeFace, centerCoordinate, centerCoordinate);
    const glm::dvec3 stepUDirection =
        regionalTileGridNodeToUnitDirection(tileKey, tilesPerCubeFace, centerCoordinate + 1.0, centerCoordinate);
    const glm::dvec3 stepVDirection =
        regionalTileGridNodeToUnitDirection(tileKey, tilesPerCubeFace, centerCoordinate, centerCoordinate + 1.0);
    const double safeRadiusMeters = std::max(planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double spacingU =
        safeRadiusMeters * std::acos(std::clamp(glm::dot(centerDirection, stepUDirection), -1.0, 1.0));
    const double spacingV =
        safeRadiusMeters * std::acos(std::clamp(glm::dot(centerDirection, stepVDirection), -1.0, 1.0));
    return std::max(0.5 * (spacingU + spacingV), 1.0);
}

namespace detail {

struct ScalarValueAndDerivative {
    double value = 0.0;
    double derivative = 0.0;
};

struct AxisTileBlendWeights {
    std::array<std::uint32_t, 2U> tileIndices{};
    std::array<double, 2U> weights{};
    std::array<double, 2U> derivatives{};
    std::uint32_t count = 0U;
};

[[nodiscard]] inline ScalarValueAndDerivative evaluateQuinticStepAndDerivative(double parameter) noexcept {
    const double clamped = std::clamp(parameter, 0.0, 1.0);
    const double squared = clamped * clamped;
    const double oneMinus = 1.0 - clamped;
    return {
        squared * clamped * (clamped * (clamped * 6.0 - 15.0) + 10.0),
        30.0 * squared * oneMinus * oneMinus,
    };
}

[[nodiscard]] inline ScalarValueAndDerivative evaluateCubeFaceEdgeWindow(double faceCoordinate,
                                                                         double halfBlendSpan) noexcept {
    const double absoluteCoordinate = std::abs(faceCoordinate);
    const double innerEdge = 1.0 - halfBlendSpan;
    const double outerEdge = 1.0 + halfBlendSpan;
    if (absoluteCoordinate <= innerEdge) {
        return {1.0, 0.0};
    }
    if (absoluteCoordinate >= outerEdge) {
        return {0.0, 0.0};
    }
    const double inverseFullSpan = 1.0 / (2.0 * halfBlendSpan);
    const ScalarValueAndDerivative step =
        evaluateQuinticStepAndDerivative((absoluteCoordinate - innerEdge) * inverseFullSpan);
    const double coordinateSign = faceCoordinate >= 0.0 ? 1.0 : -1.0;
    return {1.0 - step.value, -coordinateSign * step.derivative * inverseFullSpan};
}

[[nodiscard]] inline AxisTileBlendWeights evaluateAxisTileWeights(double continuousTileCoordinate,
                                                                  std::uint32_t tilesPerCubeFace,
                                                                  double blendHalfFraction) noexcept {
    AxisTileBlendWeights result{};
    const double tilesCountDouble = static_cast<double>(tilesPerCubeFace);
    if (continuousTileCoordinate <= blendHalfFraction) {
        result.tileIndices[0U] = 0U;
        result.weights[0U] = 1.0;
        result.count = 1U;
        return result;
    }
    if (continuousTileCoordinate >= tilesCountDouble - blendHalfFraction) {
        result.tileIndices[0U] = tilesPerCubeFace - 1U;
        result.weights[0U] = 1.0;
        result.count = 1U;
        return result;
    }
    const auto baseTile = static_cast<std::uint32_t>(
        std::clamp(std::floor(continuousTileCoordinate), 0.0, static_cast<double>(tilesPerCubeFace - 1U)));
    const double fraction = continuousTileCoordinate - static_cast<double>(baseTile);
    const double inverseBlendSpan = 1.0 / (2.0 * blendHalfFraction);
    if (fraction < blendHalfFraction && baseTile > 0U) {
        const ScalarValueAndDerivative step =
            evaluateQuinticStepAndDerivative((fraction + blendHalfFraction) * inverseBlendSpan);
        const double slope = step.derivative * inverseBlendSpan;
        result.tileIndices = {baseTile - 1U, baseTile};
        result.weights = {1.0 - step.value, step.value};
        result.derivatives = {-slope, slope};
        result.count = 2U;
        return result;
    }
    if (fraction > 1.0 - blendHalfFraction && baseTile + 1U < tilesPerCubeFace) {
        const ScalarValueAndDerivative step =
            evaluateQuinticStepAndDerivative((fraction - (1.0 - blendHalfFraction)) * inverseBlendSpan);
        const double slope = step.derivative * inverseBlendSpan;
        result.tileIndices = {baseTile, baseTile + 1U};
        result.weights = {1.0 - step.value, step.value};
        result.derivatives = {-slope, slope};
        result.count = 2U;
        return result;
    }
    result.tileIndices[0U] = baseTile;
    result.weights[0U] = 1.0;
    result.count = 1U;
    return result;
}

} // namespace detail

} // namespace derivean::engine::regionalLandscape

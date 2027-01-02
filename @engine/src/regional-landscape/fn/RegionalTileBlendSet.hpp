#pragma once

#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::regionalLandscape {

struct RegionalTileBlendWeight {
    RegionalLandscapeTileKey tileKey{};
    double localGridU = 0.0;
    double localGridV = 0.0;
    glm::dvec2 localGridUGradientEastNorth{0.0, 0.0};
    glm::dvec2 localGridVGradientEastNorth{0.0, 0.0};
    double weight = 0.0;
    glm::dvec2 weightGradientEastNorth{0.0, 0.0};
};

inline constexpr std::size_t maximumRegionalBlendTiles = 12U;

struct RegionalTileBlendSet {
    std::array<RegionalTileBlendWeight, maximumRegionalBlendTiles> entries{};
    std::uint32_t count = 0U;
};

namespace detail {

struct ActiveCubeFaceBlend {
    std::uint32_t cubeFaceIndex = 0U;
    double faceCoordinateU = 0.0;
    double faceCoordinateV = 0.0;
    glm::dvec2 faceUGradientEastNorth{0.0, 0.0};
    glm::dvec2 faceVGradientEastNorth{0.0, 0.0};
    double weight = 0.0;
    glm::dvec2 weightGradientEastNorth{0.0, 0.0};
};

} // namespace detail

// Evaluates a C^2 exact partition-of-unity tile blend set (weights sum to 1, gradients sum to 0) across tile seams,
// tile corners, cube-face edges, and cube corners with exact spherical East-North analytical Jacobians.
[[nodiscard]] inline RegionalTileBlendSet evaluateParameterizedCubeTileBlendSet(
    const glm::dvec3& unitDirection, double planetRadiusMeters, std::uint32_t tilesPerCubeFace,
    std::uint32_t tileCoreCells, std::uint32_t tileApronCells, double seamBlendHalfFraction) noexcept {
    RegionalTileBlendSet blendSet{};
    const double directionLength = glm::length(unitDirection);
    if (!std::isfinite(directionLength) || !(directionLength > 1.0e-12) || tilesPerCubeFace == 0U) {
        return blendSet;
    }
    const glm::dvec3 normalizedDirection = unitDirection / directionLength;
    glm::dvec3 eastUnit{1.0, 0.0, 0.0};
    glm::dvec3 northUnit{0.0, 1.0, 0.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(normalizedDirection, eastUnit, northUnit);

    const double inverseRadiusMeters = 1.0 / std::max(planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double faceBlendHalfSpan = (2.0 / static_cast<double>(tilesPerCubeFace)) * seamBlendHalfFraction;
    constexpr double fourOverPi = 4.0 / std::numbers::pi;
    const double jacobianScale = fourOverPi * inverseRadiusMeters;

    std::array<detail::ActiveCubeFaceBlend, 3U> activeFaces{};
    std::uint32_t activeFaceCount = 0U;
    double faceWeightSum = 0.0;
    glm::dvec2 faceWeightGradientSum{0.0, 0.0};

    for (std::uint32_t cubeFaceIndex = 0U; cubeFaceIndex < regionalCubeFaceCount; ++cubeFaceIndex) {
        const RegionalCubeFaceBasis basis = computeRegionalCubeFaceBasis(cubeFaceIndex);
        const double axisComponent = glm::dot(basis.normalAxis, normalizedDirection);
        if (!(axisComponent > minimumCubeFaceAxisAlignment)) {
            continue;
        }
        const double componentU = glm::dot(basis.axisU, normalizedDirection);
        const double componentV = glm::dot(basis.axisV, normalizedDirection);
        const double faceCoordinateU = fourOverPi * std::atan(componentU / axisComponent);
        const double faceCoordinateV = fourOverPi * std::atan(componentV / axisComponent);
        const detail::ScalarValueAndDerivative windowU =
            detail::evaluateCubeFaceEdgeWindow(faceCoordinateU, faceBlendHalfSpan);
        const detail::ScalarValueAndDerivative windowV =
            detail::evaluateCubeFaceEdgeWindow(faceCoordinateV, faceBlendHalfSpan);
        const double rawWeight = windowU.value * windowV.value;
        if (!(rawWeight > 0.0) || activeFaceCount >= 3U) {
            continue;
        }
        const double denominatorU = axisComponent * axisComponent + componentU * componentU;
        const double denominatorV = axisComponent * axisComponent + componentV * componentV;
        const double normalDotEast = glm::dot(basis.normalAxis, eastUnit);
        const double normalDotNorth = glm::dot(basis.normalAxis, northUnit);
        const glm::dvec2 gradientU{
            jacobianScale * (axisComponent * glm::dot(basis.axisU, eastUnit) - componentU * normalDotEast) /
                denominatorU,
            jacobianScale * (axisComponent * glm::dot(basis.axisU, northUnit) - componentU * normalDotNorth) /
                denominatorU,
        };
        const glm::dvec2 gradientV{
            jacobianScale * (axisComponent * glm::dot(basis.axisV, eastUnit) - componentV * normalDotEast) /
                denominatorV,
            jacobianScale * (axisComponent * glm::dot(basis.axisV, northUnit) - componentV * normalDotNorth) /
                denominatorV,
        };
        const glm::dvec2 rawGradient =
            (windowU.derivative * windowV.value) * gradientU + (windowU.value * windowV.derivative) * gradientV;
        activeFaces[activeFaceCount++] = detail::ActiveCubeFaceBlend{
            .cubeFaceIndex = cubeFaceIndex,
            .faceCoordinateU = faceCoordinateU,
            .faceCoordinateV = faceCoordinateV,
            .faceUGradientEastNorth = gradientU,
            .faceVGradientEastNorth = gradientV,
            .weight = rawWeight,
            .weightGradientEastNorth = rawGradient,
        };
        faceWeightSum += rawWeight;
        faceWeightGradientSum += rawGradient;
    }
    if (activeFaceCount == 0U || !(faceWeightSum > 0.0)) {
        return blendSet;
    }

    const double halfTilesPerFace = 0.5 * static_cast<double>(tilesPerCubeFace);
    const double coreCellsDouble = static_cast<double>(tileCoreCells);
    const double apronCellsDouble = static_cast<double>(tileApronCells);
    const double inverseFaceWeightSum = 1.0 / faceWeightSum;

    for (std::uint32_t faceSlot = 0U; faceSlot < activeFaceCount; ++faceSlot) {
        const detail::ActiveCubeFaceBlend& face = activeFaces[faceSlot];
        const double normalizedFaceWeight = activeFaceCount == 1U ? 1.0 : (face.weight * inverseFaceWeightSum);
        const glm::dvec2 normalizedFaceGradient =
            activeFaceCount == 1U
                ? glm::dvec2{0.0, 0.0}
                : (face.weightGradientEastNorth - normalizedFaceWeight * faceWeightGradientSum) * inverseFaceWeightSum;

        const double continuousTileU = (face.faceCoordinateU + 1.0) * halfTilesPerFace;
        const double continuousTileV = (face.faceCoordinateV + 1.0) * halfTilesPerFace;
        const glm::dvec2 tileUGradient = halfTilesPerFace * face.faceUGradientEastNorth;
        const glm::dvec2 tileVGradient = halfTilesPerFace * face.faceVGradientEastNorth;

        const detail::AxisTileBlendWeights weightsU =
            detail::evaluateAxisTileWeights(continuousTileU, tilesPerCubeFace, seamBlendHalfFraction);
        const detail::AxisTileBlendWeights weightsV =
            detail::evaluateAxisTileWeights(continuousTileV, tilesPerCubeFace, seamBlendHalfFraction);

        for (std::uint32_t slotV = 0U; slotV < weightsV.count; ++slotV) {
            for (std::uint32_t slotU = 0U; slotU < weightsU.count; ++slotU) {
                if (blendSet.count >= blendSet.entries.size()) {
                    continue;
                }
                const std::uint32_t tileColumn = weightsU.tileIndices[slotU];
                const std::uint32_t tileRow = weightsV.tileIndices[slotV];
                const double tileProductWeight = weightsU.weights[slotU] * weightsV.weights[slotV];
                const glm::dvec2 tileProductGradient =
                    (weightsU.derivatives[slotU] * weightsV.weights[slotV]) * tileUGradient +
                    (weightsU.weights[slotU] * weightsV.derivatives[slotV]) * tileVGradient;
                blendSet.entries[blendSet.count++] = RegionalTileBlendWeight{
                    .tileKey = {face.cubeFaceIndex, tileColumn, tileRow},
                    .localGridU =
                        apronCellsDouble + (continuousTileU - static_cast<double>(tileColumn)) * coreCellsDouble,
                    .localGridV = apronCellsDouble + (continuousTileV - static_cast<double>(tileRow)) * coreCellsDouble,
                    .localGridUGradientEastNorth = coreCellsDouble * tileUGradient,
                    .localGridVGradientEastNorth = coreCellsDouble * tileVGradient,
                    .weight = normalizedFaceWeight * tileProductWeight,
                    .weightGradientEastNorth =
                        normalizedFaceGradient * tileProductWeight + normalizedFaceWeight * tileProductGradient,
                };
            }
        }
    }
    return blendSet;
}

[[nodiscard]] inline RegionalTileBlendSet evaluateRegionalTileBlendSet(const glm::dvec3& unitDirection,
                                                                       double planetRadiusMeters,
                                                                       std::uint32_t tilesPerCubeFace) noexcept {
    return evaluateParameterizedCubeTileBlendSet(unitDirection, planetRadiusMeters, tilesPerCubeFace,
                                                 regionalTileCoreCells, regionalTileApronCells,
                                                 regionalTileSeamBlendHalfFraction);
}

} // namespace derivean::engine::regionalLandscape

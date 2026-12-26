#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::render::world {
namespace {

[[nodiscard]] float wrapUnitCoordinate(float coordinate) noexcept {
    const float wrapped = coordinate - std::floor(coordinate);
    return wrapped >= 1.0f ? 0.0f : wrapped;
}

[[nodiscard]] float evaluateQuinticFade(float fraction) noexcept {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0f - 15.0f) + 10.0f);
}

[[nodiscard]] int wrapNeighborCellIndex(int cellIndex, int periodCells) noexcept {
    return cellIndex < 0 ? cellIndex + periodCells : (cellIndex >= periodCells ? cellIndex - periodCells : cellIndex);
}

} // namespace

std::uint32_t hashSurfaceDetailKey(std::uint32_t keyValue) noexcept {
    std::uint32_t state = keyValue * 747796405U + 2891336453U;
    const std::uint32_t shiftedWord = ((state >> ((state >> 28U) + 4U)) ^ state) * 277803737U;
    return (shiftedWord >> 22U) ^ shiftedWord;
}

float hashSurfaceDetailUnitFloat(std::uint32_t keyValue) noexcept {
    constexpr float inverseTwentyFourBitRange = 1.0f / 16777216.0f;
    return static_cast<float>(hashSurfaceDetailKey(keyValue) >> 8U) * inverseTwentyFourBitRange;
}

SurfaceDetailHeightField allocateSurfaceDetailHeightField(float normalReliefSlopeScale, float horizonHeightScaleTexels,
                                                          float curvatureEdgeWearScale,
                                                          bool preserveAbsoluteHeightRange) {
    SurfaceDetailHeightField field{};
    field.heightValues.assign(surfaceDetailTextureTexelCount, 0.0f);
    field.albedoModulationValues.assign(surfaceDetailTextureTexelCount, surfaceDetailNeutralModulation);
    field.roughnessOffsetValues.assign(surfaceDetailTextureTexelCount, surfaceDetailNeutralModulation);
    field.extraEdgeWearValues.assign(surfaceDetailTextureTexelCount, 0.0f);
    field.extraCreviceOcclusionValues.assign(surfaceDetailTextureTexelCount, 1.0f);
    field.normalReliefSlopeScale = normalReliefSlopeScale;
    field.horizonHeightScaleTexels = horizonHeightScaleTexels;
    field.curvatureEdgeWearScale = curvatureEdgeWearScale;
    field.preserveAbsoluteHeightRange = preserveAbsoluteHeightRange;
    return field;
}

PeriodicGradientLattice2d buildPeriodicGradientLattice2d(int periodCellsX, int periodCellsY, std::uint32_t seedSalt) {
    PeriodicGradientLattice2d lattice{};
    lattice.periodCellsX = std::max(periodCellsX, 1);
    lattice.periodCellsY = std::max(periodCellsY, 1);
    const std::size_t paddedStrideX = static_cast<std::size_t>(lattice.periodCellsX) + 1U;
    const std::size_t paddedStrideY = static_cast<std::size_t>(lattice.periodCellsY) + 1U;
    lattice.gradientComponentsX.resize(paddedStrideX * paddedStrideY);
    lattice.gradientComponentsY.resize(paddedStrideX * paddedStrideY);

    constexpr float fullTurnRadians = 2.0f * std::numbers::pi_v<float>;
    for (int cellY = 0; cellY < lattice.periodCellsY; ++cellY) {
        for (int cellX = 0; cellX < lattice.periodCellsX; ++cellX) {
            const std::uint32_t cellKey = static_cast<std::uint32_t>(cellX) * 1597334677U ^
                                          static_cast<std::uint32_t>(cellY) * 3812015801U ^ seedSalt;
            const float angleRadians = hashSurfaceDetailUnitFloat(cellKey) * fullTurnRadians;
            const std::size_t flatOffset = static_cast<std::size_t>(cellY) * paddedStrideX + cellX;
            lattice.gradientComponentsX[flatOffset] = std::cos(angleRadians);
            lattice.gradientComponentsY[flatOffset] = std::sin(angleRadians);
        }
        const std::size_t rowBase = static_cast<std::size_t>(cellY) * paddedStrideX;
        lattice.gradientComponentsX[rowBase + static_cast<std::size_t>(lattice.periodCellsX)] =
            lattice.gradientComponentsX[rowBase];
        lattice.gradientComponentsY[rowBase + static_cast<std::size_t>(lattice.periodCellsX)] =
            lattice.gradientComponentsY[rowBase];
    }

    const std::size_t wrappedBottomRow = static_cast<std::size_t>(lattice.periodCellsY) * paddedStrideX;
    for (std::size_t columnX = 0U; columnX < paddedStrideX; ++columnX) {
        lattice.gradientComponentsX[wrappedBottomRow + columnX] = lattice.gradientComponentsX[columnX];
        lattice.gradientComponentsY[wrappedBottomRow + columnX] = lattice.gradientComponentsY[columnX];
    }
    return lattice;
}

PeriodicVoronoiLattice2d buildPeriodicVoronoiLattice2d(int periodCellsX, int periodCellsY, float jitterStrength,
                                                       std::uint32_t seedSalt) {
    PeriodicVoronoiLattice2d lattice{};
    lattice.periodCellsX = std::max(periodCellsX, 1);
    lattice.periodCellsY = std::max(periodCellsY, 1);
    const float clampedJitter = std::clamp(jitterStrength, 0.0f, 0.96f);
    lattice.cells.resize(static_cast<std::size_t>(lattice.periodCellsX) *
                         static_cast<std::size_t>(lattice.periodCellsY));

    for (int cellY = 0; cellY < lattice.periodCellsY; ++cellY) {
        for (int cellX = 0; cellX < lattice.periodCellsX; ++cellX) {
            const std::uint32_t baseKey =
                static_cast<std::uint32_t>(cellX) * 1973U + static_cast<std::uint32_t>(cellY) * 9277U + seedSalt;
            PeriodicVoronoiCell cell{};
            cell.featureOffsetX = 0.5f + (hashSurfaceDetailUnitFloat(baseKey + 11U) - 0.5f) * clampedJitter;
            cell.featureOffsetY = 0.5f + (hashSurfaceDetailUnitFloat(baseKey + 23U) - 0.5f) * clampedJitter;
            cell.facetElevation = hashSurfaceDetailUnitFloat(baseKey + 37U);
            cell.facetTiltX = hashSurfaceDetailUnitFloat(baseKey + 53U) * 2.0f - 1.0f;
            cell.facetTiltY = hashSurfaceDetailUnitFloat(baseKey + 71U) * 2.0f - 1.0f;
            cell.mineralTone = hashSurfaceDetailUnitFloat(baseKey + 89U);
            cell.variantScalar = hashSurfaceDetailUnitFloat(baseKey + 107U);
            const std::size_t cellOffset =
                static_cast<std::size_t>(cellY) * static_cast<std::size_t>(lattice.periodCellsX) + cellX;
            lattice.cells[cellOffset] = cell;
        }
    }
    return lattice;
}

float samplePeriodicGradientNoise2d(const PeriodicGradientLattice2d& lattice, float normalizedX,
                                    float normalizedY) noexcept {
    const float scaledX = wrapUnitCoordinate(normalizedX) * static_cast<float>(lattice.periodCellsX);
    const float scaledY = wrapUnitCoordinate(normalizedY) * static_cast<float>(lattice.periodCellsY);
    const int cellX = std::min(static_cast<int>(scaledX), lattice.periodCellsX - 1);
    const int cellY = std::min(static_cast<int>(scaledY), lattice.periodCellsY - 1);
    const float fractionX = scaledX - static_cast<float>(cellX);
    const float fractionY = scaledY - static_cast<float>(cellY);
    const float fadeX = evaluateQuinticFade(fractionX);
    const float fadeY = evaluateQuinticFade(fractionY);

    const std::size_t paddedStrideX = static_cast<std::size_t>(lattice.periodCellsX) + 1U;
    const std::size_t rowZeroOffset = static_cast<std::size_t>(cellY) * paddedStrideX + cellX;
    const std::size_t rowOneOffset = rowZeroOffset + paddedStrideX;

    const float dotBottomLeft =
        lattice.gradientComponentsX[rowZeroOffset] * fractionX + lattice.gradientComponentsY[rowZeroOffset] * fractionY;
    const float dotBottomRight = lattice.gradientComponentsX[rowZeroOffset + 1U] * (fractionX - 1.0f) +
                                 lattice.gradientComponentsY[rowZeroOffset + 1U] * fractionY;
    const float dotTopLeft = lattice.gradientComponentsX[rowOneOffset] * fractionX +
                             lattice.gradientComponentsY[rowOneOffset] * (fractionY - 1.0f);
    const float dotTopRight = lattice.gradientComponentsX[rowOneOffset + 1U] * (fractionX - 1.0f) +
                              lattice.gradientComponentsY[rowOneOffset + 1U] * (fractionY - 1.0f);

    const float interpolatedBottom = dotBottomLeft + (dotBottomRight - dotBottomLeft) * fadeX;
    const float interpolatedTop = dotTopLeft + (dotTopRight - dotTopLeft) * fadeX;
    return (interpolatedBottom + (interpolatedTop - interpolatedBottom) * fadeY) * 1.41421356f;
}

float samplePeriodicFractalNoise2d(float normalizedX, float normalizedY, const PeriodicGradientLattice2d& octaveLow,
                                   const PeriodicGradientLattice2d& octaveMiddle,
                                   const PeriodicGradientLattice2d& octaveHigh) noexcept {
    return samplePeriodicGradientNoise2d(octaveLow, normalizedX, normalizedY) * 0.56f +
           samplePeriodicGradientNoise2d(octaveMiddle, normalizedX, normalizedY) * 0.29f +
           samplePeriodicGradientNoise2d(octaveHigh, normalizedX, normalizedY) * 0.15f;
}

float samplePeriodicRidgedNoise2d(float normalizedX, float normalizedY, const PeriodicGradientLattice2d& octaveLow,
                                  const PeriodicGradientLattice2d& octaveMiddle,
                                  const PeriodicGradientLattice2d& octaveHigh) noexcept {
    const float ridgeLow = 1.0f - std::abs(samplePeriodicGradientNoise2d(octaveLow, normalizedX, normalizedY));
    const float ridgeMiddle = 1.0f - std::abs(samplePeriodicGradientNoise2d(octaveMiddle, normalizedX, normalizedY));
    const float ridgeHigh = 1.0f - std::abs(samplePeriodicGradientNoise2d(octaveHigh, normalizedX, normalizedY));
    return std::clamp(ridgeLow * ridgeLow * 0.56f + ridgeMiddle * ridgeMiddle * 0.29f + ridgeHigh * ridgeHigh * 0.15f,
                      0.0f, 1.0f);
}

PeriodicDetailVoronoiSample samplePeriodicVoronoi2d(const PeriodicVoronoiLattice2d& lattice, float normalizedX,
                                                    float normalizedY) noexcept {
    const float scaledX = wrapUnitCoordinate(normalizedX) * static_cast<float>(lattice.periodCellsX);
    const float scaledY = wrapUnitCoordinate(normalizedY) * static_cast<float>(lattice.periodCellsY);
    const int baseCellX = std::min(static_cast<int>(scaledX), lattice.periodCellsX - 1);
    const int baseCellY = std::min(static_cast<int>(scaledY), lattice.periodCellsY - 1);
    const float fractionX = scaledX - static_cast<float>(baseCellX);
    const float fractionY = scaledY - static_cast<float>(baseCellY);

    const std::array<int, 3U> wrappedColumns{
        wrapNeighborCellIndex(baseCellX - 1, lattice.periodCellsX),
        baseCellX,
        wrapNeighborCellIndex(baseCellX + 1, lattice.periodCellsX),
    };
    const std::array<int, 3U> wrappedRows{
        wrapNeighborCellIndex(baseCellY - 1, lattice.periodCellsY),
        baseCellY,
        wrapNeighborCellIndex(baseCellY + 1, lattice.periodCellsY),
    };

    std::array<float, 9U> relativeVectorsX{};
    std::array<float, 9U> relativeVectorsY{};
    std::array<float, 9U> squaredDistances{};
    std::size_t nearestSlot = 0U;
    float nearestSquaredDistance = 1.0e9f;
    const PeriodicVoronoiCell* nearestCell = &lattice.cells[0U];

    const std::size_t rowStride = static_cast<std::size_t>(lattice.periodCellsX);
    for (int neighborRow = 0; neighborRow < 3; ++neighborRow) {
        const std::size_t rowOffset = static_cast<std::size_t>(wrappedRows[neighborRow]) * rowStride;
        const float shiftY = static_cast<float>(neighborRow - 1) - fractionY;
        for (int neighborColumn = 0; neighborColumn < 3; ++neighborColumn) {
            const std::size_t slotIndex =
                static_cast<std::size_t>(neighborRow) * 3U + static_cast<std::size_t>(neighborColumn);
            const PeriodicVoronoiCell& candidateCell = lattice.cells[rowOffset + wrappedColumns[neighborColumn]];
            const float vectorX = static_cast<float>(neighborColumn - 1) + candidateCell.featureOffsetX - fractionX;
            const float vectorY = shiftY + candidateCell.featureOffsetY;
            const float distanceSquared = vectorX * vectorX + vectorY * vectorY;
            relativeVectorsX[slotIndex] = vectorX;
            relativeVectorsY[slotIndex] = vectorY;
            squaredDistances[slotIndex] = distanceSquared;
            if (distanceSquared < nearestSquaredDistance) {
                nearestSquaredDistance = distanceSquared;
                nearestSlot = slotIndex;
                nearestCell = &candidateCell;
            }
        }
    }

    const float bestVectorX = relativeVectorsX[nearestSlot];
    const float bestVectorY = relativeVectorsY[nearestSlot];
    float minimumEdgeDistance = 4.0f;
    for (std::size_t slotIndex = 0U; slotIndex < 9U; ++slotIndex) {
        if (slotIndex == nearestSlot) {
            continue;
        }
        const float separationX = relativeVectorsX[slotIndex] - bestVectorX;
        const float separationY = relativeVectorsY[slotIndex] - bestVectorY;
        const float separationSquared = separationX * separationX + separationY * separationY;
        if (separationSquared > 1.0e-8f) {
            const float bisectorDistance =
                (squaredDistances[slotIndex] - nearestSquaredDistance) / (2.0f * std::sqrt(separationSquared));
            minimumEdgeDistance = std::min(minimumEdgeDistance, bisectorDistance);
        }
    }

    PeriodicDetailVoronoiSample result{};
    result.nearestDistance = std::sqrt(nearestSquaredDistance);
    result.edgeDistance = std::max(minimumEdgeDistance, 0.0f);
    result.offsetFromFeatureX = -bestVectorX;
    result.offsetFromFeatureY = -bestVectorY;
    result.facetElevation = nearestCell->facetElevation;
    result.facetTiltX = nearestCell->facetTiltX;
    result.facetTiltY = nearestCell->facetTiltY;
    result.mineralTone = nearestCell->mineralTone;
    result.variantScalar = nearestCell->variantScalar;
    return result;
}

} // namespace derivean::render::world

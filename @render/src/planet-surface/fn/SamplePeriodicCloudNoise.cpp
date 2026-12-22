#include "planet-surface/fn/SamplePeriodicCloudNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

struct PeriodicSampleCoordinates {
    int baseCellX = 0;
    int baseCellY = 0;
    int baseCellZ = 0;
    float fractionX = 0.0f;
    float fractionY = 0.0f;
    float fractionZ = 0.0f;
};

[[nodiscard]] glm::vec3 evaluatePermutedCongruentialHash3d(std::uint32_t latticeX, std::uint32_t latticeY,
                                                           std::uint32_t latticeZ) noexcept {
    std::uint32_t stateX = latticeX * 1664525U + 1013904223U;
    std::uint32_t stateY = latticeY * 1664525U + 1013904223U;
    std::uint32_t stateZ = latticeZ * 1664525U + 1013904223U;
    stateX += stateY * stateZ;
    stateY += stateZ * stateX;
    stateZ += stateX * stateY;
    stateX ^= stateX >> 16U;
    stateY ^= stateY >> 16U;
    stateZ ^= stateZ >> 16U;
    stateX += stateY * stateZ;
    stateY += stateZ * stateX;
    stateZ += stateX * stateY;
    constexpr float inverseMaximumUnsigned32Bit = 1.0f / 4294967295.0f;
    return {static_cast<float>(stateX) * inverseMaximumUnsigned32Bit,
            static_cast<float>(stateY) * inverseMaximumUnsigned32Bit,
            static_cast<float>(stateZ) * inverseMaximumUnsigned32Bit};
}

[[nodiscard]] int wrapPeriodicCell(int coordinate, int periodCells) noexcept {
    const int remainder = coordinate % periodCells;
    return remainder < 0 ? (remainder + periodCells) : remainder;
}

[[nodiscard]] PeriodicSampleCoordinates decomposePeriodicCoordinates(int periodCells, float normalizedX,
                                                                     float normalizedY, float normalizedZ) noexcept {
    const float scaledX = normalizedX * static_cast<float>(periodCells);
    const float scaledY = normalizedY * static_cast<float>(periodCells);
    const float scaledZ = normalizedZ * static_cast<float>(periodCells);
    const int baseCellX = static_cast<int>(std::floor(scaledX));
    const int baseCellY = static_cast<int>(std::floor(scaledY));
    const int baseCellZ = static_cast<int>(std::floor(scaledZ));
    return PeriodicSampleCoordinates{
        .baseCellX = baseCellX,
        .baseCellY = baseCellY,
        .baseCellZ = baseCellZ,
        .fractionX = scaledX - static_cast<float>(baseCellX),
        .fractionY = scaledY - static_cast<float>(baseCellY),
        .fractionZ = scaledZ - static_cast<float>(baseCellZ),
    };
}

} // namespace

PeriodicNoiseLattice buildPeriodicNoiseLattice(int periodCells) {
    PeriodicNoiseLattice lattice{};
    lattice.periodCells = periodCells;
    const std::size_t periodExtent = static_cast<std::size_t>(periodCells);
    const std::size_t totalCells = periodExtent * periodExtent * periodExtent;
    lattice.featurePoints.resize(totalCells);
    lattice.unitGradients.resize(totalCells);

    const std::uint32_t latticeSalt = static_cast<std::uint32_t>(periodCells) * 2654435761U;
    const std::uint32_t gradientSalt = latticeSalt ^ 2246822519U;
    for (int cellZ = 0; cellZ < periodCells; ++cellZ) {
        for (int cellY = 0; cellY < periodCells; ++cellY) {
            for (int cellX = 0; cellX < periodCells; ++cellX) {
                const std::size_t flatIndex =
                    (static_cast<std::size_t>(cellZ) * periodExtent + static_cast<std::size_t>(cellY)) * periodExtent +
                    static_cast<std::size_t>(cellX);
                lattice.featurePoints[flatIndex] = evaluatePermutedCongruentialHash3d(
                    static_cast<std::uint32_t>(cellX) ^ latticeSalt, static_cast<std::uint32_t>(cellY) + latticeSalt,
                    static_cast<std::uint32_t>(cellZ) ^ (latticeSalt >> 7U));
                const glm::vec3 gradientHash = evaluatePermutedCongruentialHash3d(
                    static_cast<std::uint32_t>(cellX) + gradientSalt, static_cast<std::uint32_t>(cellY) ^ gradientSalt,
                    static_cast<std::uint32_t>(cellZ) + (gradientSalt >> 11U));
                const float gradientX = gradientHash.x * 2.0f - 1.0f;
                const float gradientY = gradientHash.y * 2.0f - 1.0f;
                const float gradientZ = gradientHash.z * 2.0f - 1.0f;
                const float inverseLength =
                    1.0f /
                    std::max(std::sqrt(gradientX * gradientX + gradientY * gradientY + gradientZ * gradientZ), 1.0e-6f);
                lattice.unitGradients[flatIndex] = {gradientX * inverseLength, gradientY * inverseLength,
                                                    gradientZ * inverseLength};
            }
        }
    }
    return lattice;
}

float samplePeriodicLatticeWorley(const PeriodicNoiseLattice& lattice, float normalizedX, float normalizedY,
                                  float normalizedZ) noexcept {
    const int periodCells = lattice.periodCells;
    const std::size_t periodExtent = static_cast<std::size_t>(periodCells);
    const PeriodicSampleCoordinates sample =
        decomposePeriodicCoordinates(periodCells, normalizedX, normalizedY, normalizedZ);
    float minimumSquaredDistance = 1.0f;
    for (int offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const std::size_t zOffset =
            static_cast<std::size_t>(wrapPeriodicCell(sample.baseCellZ + offsetZ, periodCells)) * periodExtent;
        for (int offsetY = -1; offsetY <= 1; ++offsetY) {
            const std::size_t yzOffset =
                (zOffset + static_cast<std::size_t>(wrapPeriodicCell(sample.baseCellY + offsetY, periodCells))) *
                periodExtent;
            for (int offsetX = -1; offsetX <= 1; ++offsetX) {
                const glm::vec3& feature =
                    lattice.featurePoints[yzOffset + static_cast<std::size_t>(
                                                         wrapPeriodicCell(sample.baseCellX + offsetX, periodCells))];
                const float deltaX = feature.x + static_cast<float>(offsetX) - sample.fractionX;
                const float deltaY = feature.y + static_cast<float>(offsetY) - sample.fractionY;
                const float deltaZ = feature.z + static_cast<float>(offsetZ) - sample.fractionZ;
                const float squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                if (squaredDistance < minimumSquaredDistance) {
                    minimumSquaredDistance = squaredDistance;
                }
            }
        }
    }
    return 1.0f - std::min(std::sqrt(minimumSquaredDistance), 1.0f);
}

float samplePeriodicLatticePerlin(const PeriodicNoiseLattice& lattice, float normalizedX, float normalizedY,
                                  float normalizedZ) noexcept {
    const int periodCells = lattice.periodCells;
    const std::size_t periodExtent = static_cast<std::size_t>(periodCells);
    const PeriodicSampleCoordinates sample =
        decomposePeriodicCoordinates(periodCells, normalizedX, normalizedY, normalizedZ);
    const auto quinticEase = [](float value) noexcept {
        return value * value * value * (value * (value * 6.0f - 15.0f) + 10.0f);
    };
    const float easedX = quinticEase(sample.fractionX);
    const float easedY = quinticEase(sample.fractionY);
    const float easedZ = quinticEase(sample.fractionZ);

    const int wrappedX[2] = {wrapPeriodicCell(sample.baseCellX, periodCells),
                             wrapPeriodicCell(sample.baseCellX + 1, periodCells)};
    const int wrappedY[2] = {wrapPeriodicCell(sample.baseCellY, periodCells),
                             wrapPeriodicCell(sample.baseCellY + 1, periodCells)};
    const int wrappedZ[2] = {wrapPeriodicCell(sample.baseCellZ, periodCells),
                             wrapPeriodicCell(sample.baseCellZ + 1, periodCells)};
    const float weightsX[2] = {1.0f - easedX, easedX};
    const float weightsY[2] = {1.0f - easedY, easedY};
    const float weightsZ[2] = {1.0f - easedZ, easedZ};

    float accumulated = 0.0f;
    for (int cornerZ = 0; cornerZ <= 1; ++cornerZ) {
        const std::size_t zOffset = static_cast<std::size_t>(wrappedZ[cornerZ]) * periodExtent;
        for (int cornerY = 0; cornerY <= 1; ++cornerY) {
            const std::size_t yzOffset = (zOffset + static_cast<std::size_t>(wrappedY[cornerY])) * periodExtent;
            for (int cornerX = 0; cornerX <= 1; ++cornerX) {
                const glm::vec3& gradient =
                    lattice.unitGradients[yzOffset + static_cast<std::size_t>(wrappedX[cornerX])];
                const float dotProduct = gradient.x * (sample.fractionX - static_cast<float>(cornerX)) +
                                         gradient.y * (sample.fractionY - static_cast<float>(cornerY)) +
                                         gradient.z * (sample.fractionZ - static_cast<float>(cornerZ));
                accumulated += weightsX[cornerX] * weightsY[cornerY] * weightsZ[cornerZ] * dotProduct;
            }
        }
    }
    return accumulated;
}

float sampleWorleyThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                               const PeriodicNoiseLattice& octaveLow, const PeriodicNoiseLattice& octaveMiddle,
                               const PeriodicNoiseLattice& octaveHigh) noexcept {
    return samplePeriodicLatticeWorley(octaveLow, normalizedX, normalizedY, normalizedZ) * 0.625f +
           samplePeriodicLatticeWorley(octaveMiddle, normalizedX, normalizedY, normalizedZ) * 0.25f +
           samplePeriodicLatticeWorley(octaveHigh, normalizedX, normalizedY, normalizedZ) * 0.125f;
}

float samplePerlinThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                               const PeriodicNoiseLattice& octaveLow, const PeriodicNoiseLattice& octaveMiddle,
                               const PeriodicNoiseLattice& octaveHigh, float contrastScale) noexcept {
    const float sum = samplePeriodicLatticePerlin(octaveLow, normalizedX, normalizedY, normalizedZ) +
                      samplePeriodicLatticePerlin(octaveMiddle, normalizedX, normalizedY, normalizedZ) * 0.5f +
                      samplePeriodicLatticePerlin(octaveHigh, normalizedX, normalizedY, normalizedZ) * 0.25f;
    return std::clamp(sum * contrastScale + 0.5f, 0.0f, 1.0f);
}

} // namespace derivean::render::world

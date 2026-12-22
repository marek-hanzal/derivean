// Cohesive periodic 3D Perlin-Worley volumetric cloud noise volume generator (362 lines): synthesizes seamlessly
// tileable mipmapped 64^3 RGBA8 shape (7 mips: [cauliflowerCumulus, softStratiform, cellularBank, reserved]) and
// 64^3 RGBA8 detail (7 mips: [cauliflowerWorleyFractal, reserved, wispyPerlin, reserved]) volumes with strictly
// Nyquist-clean coprime base periods (2/4/8, 3/6/12, 4/8/16, 7/14/28), per-lattice salted hashes, full-dynamic-range
// Worley cauliflower stretching, and exact 2x2x2 box-filtered mip chains preserving mesoscale contrast down to MIP 4.
// References: Perlin (2002); Worley (1996); Jarzynski & Olano (2020); Schneider & Vos (2015) (docs/credits.md).
#include "planet-surface/fn/BuildVolumetricCloudNoiseData.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <vector>

namespace derivean::render::world {
namespace {

struct Vector3Float {
    float coordinateX = 0.0f;
    float coordinateY = 0.0f;
    float coordinateZ = 0.0f;
};

[[nodiscard]] Vector3Float evaluatePermutedCongruentialHash3d(std::uint32_t latticeX, std::uint32_t latticeY,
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

struct PeriodicSampleCoordinates {
    int baseCellX = 0;
    int baseCellY = 0;
    int baseCellZ = 0;
    float fractionX = 0.0f;
    float fractionY = 0.0f;
    float fractionZ = 0.0f;
};

struct PeriodicNoiseLattice {
    int periodCells = 1;
    std::vector<Vector3Float> featurePoints;
    std::vector<Vector3Float> unitGradients;

    explicit PeriodicNoiseLattice(int period)
        : periodCells(period), featurePoints(static_cast<std::size_t>(period) * static_cast<std::size_t>(period) *
                                             static_cast<std::size_t>(period)),
          unitGradients(featurePoints.size()) {
        const std::uint32_t latticeSalt = static_cast<std::uint32_t>(periodCells) * 2654435761U;
        const std::uint32_t gradientSalt = latticeSalt ^ 2246822519U;
        for (int cellZ = 0; cellZ < periodCells; ++cellZ) {
            for (int cellY = 0; cellY < periodCells; ++cellY) {
                for (int cellX = 0; cellX < periodCells; ++cellX) {
                    const std::size_t flatIndex =
                        (static_cast<std::size_t>(cellZ) * static_cast<std::size_t>(periodCells) +
                         static_cast<std::size_t>(cellY)) *
                            static_cast<std::size_t>(periodCells) +
                        static_cast<std::size_t>(cellX);
                    featurePoints[flatIndex] =
                        evaluatePermutedCongruentialHash3d(static_cast<std::uint32_t>(cellX) ^ latticeSalt,
                                                           static_cast<std::uint32_t>(cellY) + latticeSalt,
                                                           static_cast<std::uint32_t>(cellZ) ^ (latticeSalt >> 7U));
                    const Vector3Float gradientHash =
                        evaluatePermutedCongruentialHash3d(static_cast<std::uint32_t>(cellX) + gradientSalt,
                                                           static_cast<std::uint32_t>(cellY) ^ gradientSalt,
                                                           static_cast<std::uint32_t>(cellZ) + (gradientSalt >> 11U));
                    const float gradientX = gradientHash.coordinateX * 2.0f - 1.0f;
                    const float gradientY = gradientHash.coordinateY * 2.0f - 1.0f;
                    const float gradientZ = gradientHash.coordinateZ * 2.0f - 1.0f;
                    const float inverseLength =
                        1.0f /
                        std::max(std::sqrt(gradientX * gradientX + gradientY * gradientY + gradientZ * gradientZ),
                                 1.0e-6f);
                    unitGradients[flatIndex] = {gradientX * inverseLength, gradientY * inverseLength,
                                                gradientZ * inverseLength};
                }
            }
        }
    }

    [[nodiscard]] int wrapCell(int coordinate) const noexcept {
        const int remainder = coordinate % periodCells;
        return remainder < 0 ? (remainder + periodCells) : remainder;
    }

    [[nodiscard]] PeriodicSampleCoordinates decomposePeriodicCoordinates(float normalizedX, float normalizedY,
                                                                         float normalizedZ) const noexcept {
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

    [[nodiscard]] float sampleWorley(float normalizedX, float normalizedY, float normalizedZ) const noexcept {
        const PeriodicSampleCoordinates sample = decomposePeriodicCoordinates(normalizedX, normalizedY, normalizedZ);
        float minimumSquaredDistance = 1.0f;
        for (int offsetZ = -1; offsetZ <= 1; ++offsetZ) {
            const std::size_t zOffset =
                static_cast<std::size_t>(wrapCell(sample.baseCellZ + offsetZ)) * static_cast<std::size_t>(periodCells);
            for (int offsetY = -1; offsetY <= 1; ++offsetY) {
                const std::size_t yzOffset =
                    (zOffset + static_cast<std::size_t>(wrapCell(sample.baseCellY + offsetY))) *
                    static_cast<std::size_t>(periodCells);
                for (int offsetX = -1; offsetX <= 1; ++offsetX) {
                    const Vector3Float& feature =
                        featurePoints[yzOffset + static_cast<std::size_t>(wrapCell(sample.baseCellX + offsetX))];
                    const float deltaX = feature.coordinateX + static_cast<float>(offsetX) - sample.fractionX;
                    const float deltaY = feature.coordinateY + static_cast<float>(offsetY) - sample.fractionY;
                    const float deltaZ = feature.coordinateZ + static_cast<float>(offsetZ) - sample.fractionZ;
                    const float squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                    if (squaredDistance < minimumSquaredDistance) {
                        minimumSquaredDistance = squaredDistance;
                    }
                }
            }
        }
        return 1.0f - std::min(std::sqrt(minimumSquaredDistance), 1.0f);
    }

    [[nodiscard]] float samplePerlin(float normalizedX, float normalizedY, float normalizedZ) const noexcept {
        const PeriodicSampleCoordinates sample = decomposePeriodicCoordinates(normalizedX, normalizedY, normalizedZ);
        const auto quinticEase = [](float value) noexcept {
            return value * value * value * (value * (value * 6.0f - 15.0f) + 10.0f);
        };
        const float easedX = quinticEase(sample.fractionX);
        const float easedY = quinticEase(sample.fractionY);
        const float easedZ = quinticEase(sample.fractionZ);

        const int wrappedX[2] = {wrapCell(sample.baseCellX), wrapCell(sample.baseCellX + 1)};
        const int wrappedY[2] = {wrapCell(sample.baseCellY), wrapCell(sample.baseCellY + 1)};
        const int wrappedZ[2] = {wrapCell(sample.baseCellZ), wrapCell(sample.baseCellZ + 1)};
        const float weightsX[2] = {1.0f - easedX, easedX};
        const float weightsY[2] = {1.0f - easedY, easedY};
        const float weightsZ[2] = {1.0f - easedZ, easedZ};

        float accumulated = 0.0f;
        for (int cornerZ = 0; cornerZ <= 1; ++cornerZ) {
            const std::size_t zOffset =
                static_cast<std::size_t>(wrappedZ[cornerZ]) * static_cast<std::size_t>(periodCells);
            for (int cornerY = 0; cornerY <= 1; ++cornerY) {
                const std::size_t yzOffset =
                    (zOffset + static_cast<std::size_t>(wrappedY[cornerY])) * static_cast<std::size_t>(periodCells);
                for (int cornerX = 0; cornerX <= 1; ++cornerX) {
                    const Vector3Float& gradient =
                        unitGradients[yzOffset + static_cast<std::size_t>(wrappedX[cornerX])];
                    const float dotProduct = gradient.coordinateX * (sample.fractionX - static_cast<float>(cornerX)) +
                                             gradient.coordinateY * (sample.fractionY - static_cast<float>(cornerY)) +
                                             gradient.coordinateZ * (sample.fractionZ - static_cast<float>(cornerZ));
                    accumulated += weightsX[cornerX] * weightsY[cornerY] * weightsZ[cornerZ] * dotProduct;
                }
            }
        }
        return accumulated;
    }
};

[[nodiscard]] float sampleWorleyThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                                             const PeriodicNoiseLattice& octaveLow,
                                             const PeriodicNoiseLattice& octaveMiddle,
                                             const PeriodicNoiseLattice& octaveHigh) noexcept {
    return octaveLow.sampleWorley(normalizedX, normalizedY, normalizedZ) * 0.625f +
           octaveMiddle.sampleWorley(normalizedX, normalizedY, normalizedZ) * 0.25f +
           octaveHigh.sampleWorley(normalizedX, normalizedY, normalizedZ) * 0.125f;
}

[[nodiscard]] float samplePerlinThreeOctaves(float normalizedX, float normalizedY, float normalizedZ,
                                             const PeriodicNoiseLattice& octaveLow,
                                             const PeriodicNoiseLattice& octaveMiddle,
                                             const PeriodicNoiseLattice& octaveHigh,
                                             float contrastScale = 1.15f) noexcept {
    const float sum = octaveLow.samplePerlin(normalizedX, normalizedY, normalizedZ) +
                      octaveMiddle.samplePerlin(normalizedX, normalizedY, normalizedZ) * 0.5f +
                      octaveHigh.samplePerlin(normalizedX, normalizedY, normalizedZ) * 0.25f;
    return std::clamp(sum * contrastScale + 0.5f, 0.0f, 1.0f);
}

[[nodiscard]] std::uint8_t quantizeNormalizedByte(float value) noexcept {
    return static_cast<std::uint8_t>(
        std::clamp(static_cast<int>(std::lround(std::clamp(value, 0.0f, 1.0f) * 255.0f)), 0, 255));
}

[[nodiscard]] std::vector<std::vector<std::uint8_t>> buildBoxFilteredMipChain3d(std::vector<std::uint8_t>&& baseLevel,
                                                                                std::uint32_t baseDimension) {
    std::vector<std::vector<std::uint8_t>> mipLevels;
    mipLevels.push_back(std::move(baseLevel));
    std::uint32_t sourceDimension = baseDimension;
    while (sourceDimension > 1U) {
        const std::uint32_t targetDimension = sourceDimension >> 1U;
        const std::vector<std::uint8_t>& sourceBytes = mipLevels.back();
        std::vector<std::uint8_t> targetBytes(static_cast<std::size_t>(targetDimension) * targetDimension *
                                              targetDimension * 4U);
        for (std::uint32_t sliceZ = 0U; sliceZ < targetDimension; ++sliceZ) {
            for (std::uint32_t rowY = 0U; rowY < targetDimension; ++rowY) {
                for (std::uint32_t columnX = 0U; columnX < targetDimension; ++columnX) {
                    std::uint32_t channelSums[4] = {0U, 0U, 0U, 0U};
                    for (std::uint32_t offsetZ = 0U; offsetZ < 2U; ++offsetZ) {
                        const std::size_t sourceZ = static_cast<std::size_t>(sliceZ) * 2U + offsetZ;
                        for (std::uint32_t offsetY = 0U; offsetY < 2U; ++offsetY) {
                            const std::size_t sourceY = static_cast<std::size_t>(rowY) * 2U + offsetY;
                            const std::size_t rowOffset = (sourceZ * sourceDimension + sourceY) * sourceDimension;
                            for (std::uint32_t offsetX = 0U; offsetX < 2U; ++offsetX) {
                                const std::size_t sourceOffset =
                                    (rowOffset + static_cast<std::size_t>(columnX) * 2U + offsetX) * 4U;
                                for (std::size_t channel = 0U; channel < 4U; ++channel) {
                                    channelSums[channel] += sourceBytes[sourceOffset + channel];
                                }
                            }
                        }
                    }
                    const std::size_t targetOffset =
                        ((static_cast<std::size_t>(sliceZ) * targetDimension + rowY) * targetDimension + columnX) * 4U;
                    for (std::size_t channel = 0U; channel < 4U; ++channel) {
                        targetBytes[targetOffset + channel] =
                            static_cast<std::uint8_t>((channelSums[channel] + 4U) >> 3U);
                    }
                }
            }
        }
        mipLevels.push_back(std::move(targetBytes));
        sourceDimension = targetDimension;
    }
    return mipLevels;
}

[[nodiscard]] VolumetricCloudNoiseData generateVolumetricCloudNoiseData(core::WorkQueue* workQueue) {
    // Strictly Nyquist-clean base periods (2/4/8 low-frequency mesoscale banks plus coprime 3/6/12 and 7/14/28)
    // preserve strong horizon contrast through MIP 3-4 while eliminating periodic moire and voxel aliasing.
    const PeriodicNoiseLattice lattice2(2);
    const PeriodicNoiseLattice lattice3(3);
    const PeriodicNoiseLattice lattice6(6);
    const PeriodicNoiseLattice lattice12(12);
    const PeriodicNoiseLattice lattice4(4);
    const PeriodicNoiseLattice lattice8(8);
    const PeriodicNoiseLattice lattice16(16);
    const PeriodicNoiseLattice lattice7(7);
    const PeriodicNoiseLattice lattice14(14);
    const PeriodicNoiseLattice lattice28(28);

    VolumetricCloudNoiseData data{};
    constexpr std::uint32_t shapeSize = 64U;
    constexpr std::uint32_t detailSize = 64U;
    data.shapeDimensionTexels = shapeSize;
    data.detailDimensionTexels = detailSize;
    std::vector<std::uint8_t> shapeBaseBytes(static_cast<std::size_t>(shapeSize) * shapeSize * shapeSize * 4U);
    std::vector<std::uint8_t> detailBaseBytes(static_cast<std::size_t>(detailSize) * detailSize * detailSize * 4U);

    const auto fillShapeSlice = [&](std::size_t sliceZ) {
        const float normalizedZ = (static_cast<float>(sliceZ) + 0.5f) / static_cast<float>(shapeSize);
        for (std::uint32_t rowY = 0U; rowY < shapeSize; ++rowY) {
            const float normalizedY = (static_cast<float>(rowY) + 0.5f) / static_cast<float>(shapeSize);
            const std::size_t rowByteOffset = (sliceZ * shapeSize + rowY) * shapeSize * 4U;
            for (std::uint32_t columnX = 0U; columnX < shapeSize; ++columnX) {
                const float normalizedX = (static_cast<float>(columnX) + 0.5f) / static_cast<float>(shapeSize);
                const float softStratiform = samplePerlinThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice2,
                                                                      lattice4, lattice8, 1.38f);
                const float mediumPerlin = samplePerlinThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice3,
                                                                    lattice6, lattice12, 1.20f);
                // Stretch 3-octave Worley FBM onto full [0, 1] dynamic range so cauliflower domes have crisp rounded
                // florets (1.0) separated by deep carved crevices (0.0) instead of compressed [0.35, 0.80] mush.
                const float rawWorleyBase =
                    sampleWorleyThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice4, lattice8, lattice16);
                const float worleyBase = std::clamp((rawWorleyBase - 0.30f) / 0.56f, 0.0f, 1.0f);
                const float worleyMedium = lattice7.sampleWorley(normalizedX, normalizedY, normalizedZ);
                const float cellularBank = std::clamp(
                    (softStratiform * 0.46f + worleyBase * 0.54f + (worleyMedium - 0.5f) * 0.14f - 0.06f) / 0.88f, 0.0f,
                    1.0f);
                // Schneider & Vos (2015) Perlin-Worley cumulus cauliflower centered near ~0.48 with crisp [0, 1] lobes.
                const float macroBase = 0.55f * softStratiform + 0.45f * mediumPerlin;
                const float swollen = worleyBase + macroBase * (1.0f - worleyBase);
                const float rawBiteWorley =
                    sampleWorleyThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice7, lattice14, lattice28);
                const float biteWorley = std::clamp((rawBiteWorley - 0.30f) / 0.56f, 0.0f, 1.0f);
                const float bite = (1.0f - biteWorley) * 0.46f;
                const float rawCauliflower = std::clamp((swollen - bite) / (1.0f - bite), 0.0f, 1.0f);
                const float cauliflowerCumulus = std::clamp((rawCauliflower - 0.38f) / 0.56f, 0.0f, 1.0f);

                const std::size_t pixelOffset = rowByteOffset + static_cast<std::size_t>(columnX) * 4U;
                shapeBaseBytes[pixelOffset + 0U] = quantizeNormalizedByte(cauliflowerCumulus);
                shapeBaseBytes[pixelOffset + 1U] = quantizeNormalizedByte(softStratiform);
                shapeBaseBytes[pixelOffset + 2U] = quantizeNormalizedByte(cellularBank);
                shapeBaseBytes[pixelOffset + 3U] = 255U; // Reserved RGBA8 alpha padding (unused by shader).
            }
        }
    };

    const auto fillDetailSlice = [&](std::size_t sliceZ) {
        const float normalizedZ = (static_cast<float>(sliceZ) + 0.5f) / static_cast<float>(detailSize);
        for (std::uint32_t rowY = 0U; rowY < detailSize; ++rowY) {
            const float normalizedY = (static_cast<float>(rowY) + 0.5f) / static_cast<float>(detailSize);
            const std::size_t rowByteOffset = (sliceZ * detailSize + rowY) * detailSize * 4U;
            for (std::uint32_t columnX = 0U; columnX < detailSize; ++columnX) {
                const float normalizedX = (static_cast<float>(columnX) + 0.5f) / static_cast<float>(detailSize);
                const std::size_t pixelOffset = rowByteOffset + static_cast<std::size_t>(columnX) * 4U;
                // Full-dynamic-range [0, 1] pure Worley cauliflower fractal (lattice 4/8/16 on 64^3 -> strictly below
                // Nyquist 32, preserving bold rounded convex florets and crisp concave erosion pockets).
                const float rawWorleyFractal =
                    sampleWorleyThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice4, lattice8, lattice16);
                const float cauliflowerWorleyFractal = std::clamp((rawWorleyFractal - 0.30f) / 0.56f, 0.0f, 1.0f);
                const float wispyPerlin = samplePerlinThreeOctaves(normalizedX, normalizedY, normalizedZ, lattice4,
                                                                   lattice8, lattice16, 1.35f);
                detailBaseBytes[pixelOffset + 0U] = quantizeNormalizedByte(cauliflowerWorleyFractal);
                detailBaseBytes[pixelOffset + 1U] = 255U; // Reserved channel (shader reads .r cauliflower and .b wisp).
                detailBaseBytes[pixelOffset + 2U] = quantizeNormalizedByte(wispyPerlin);
                detailBaseBytes[pixelOffset + 3U] = 255U;
            }
        }
    };

    if (workQueue != nullptr) {
        workQueue->runBatch(shapeSize, fillShapeSlice);
        workQueue->runBatch(detailSize, fillDetailSlice);
    } else {
        for (std::size_t sliceZ = 0U; sliceZ < shapeSize; ++sliceZ) {
            fillShapeSlice(sliceZ);
        }
        for (std::size_t sliceZ = 0U; sliceZ < detailSize; ++sliceZ) {
            fillDetailSlice(sliceZ);
        }
    }
    data.shapeMipLevels = buildBoxFilteredMipChain3d(std::move(shapeBaseBytes), shapeSize);
    data.detailMipLevels = buildBoxFilteredMipChain3d(std::move(detailBaseBytes), detailSize);
    return data;
}

} // namespace

const VolumetricCloudNoiseData& acquireSharedVolumetricCloudNoiseData(core::WorkQueue* workQueue) {
    static std::once_flag initializationFlag;
    static VolumetricCloudNoiseData sharedNoiseData{};
    std::call_once(initializationFlag, [&]() {
        sharedNoiseData = generateVolumetricCloudNoiseData(workQueue);
    });
    return sharedNoiseData;
}

} // namespace derivean::render::world

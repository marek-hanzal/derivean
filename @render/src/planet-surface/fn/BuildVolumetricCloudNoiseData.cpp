#include "planet-surface/fn/BuildVolumetricCloudNoiseData.hpp"

#include "planet-surface/fn/SamplePeriodicCloudNoise.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <utility>
#include <vector>

namespace derivean::render::world {
namespace {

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
    // References: Perlin (2002); Worley (1996); Jarzynski & Olano (2020); Schneider & Vos (2015) (docs/credits.md).
    const PeriodicNoiseLattice lattice2 = buildPeriodicNoiseLattice(2);
    const PeriodicNoiseLattice lattice3 = buildPeriodicNoiseLattice(3);
    const PeriodicNoiseLattice lattice6 = buildPeriodicNoiseLattice(6);
    const PeriodicNoiseLattice lattice12 = buildPeriodicNoiseLattice(12);
    const PeriodicNoiseLattice lattice4 = buildPeriodicNoiseLattice(4);
    const PeriodicNoiseLattice lattice8 = buildPeriodicNoiseLattice(8);
    const PeriodicNoiseLattice lattice16 = buildPeriodicNoiseLattice(16);
    const PeriodicNoiseLattice lattice7 = buildPeriodicNoiseLattice(7);
    const PeriodicNoiseLattice lattice14 = buildPeriodicNoiseLattice(14);
    const PeriodicNoiseLattice lattice28 = buildPeriodicNoiseLattice(28);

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
                const float worleyMedium = samplePeriodicLatticeWorley(lattice7, normalizedX, normalizedY, normalizedZ);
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

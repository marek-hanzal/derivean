#include "surface-detail-textures/fn/BuildSurfaceDetailTextureData.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/BakeSurfaceDetailLayerMips.hpp"
#include "surface-detail-textures/fn/GenerateAeolianDetailLayer.hpp"
#include "surface-detail-textures/fn/GenerateIgneousDetailLayers.hpp"
#include "surface-detail-textures/fn/GenerateLooseSurficialDetailLayers.hpp"
#include "surface-detail-textures/fn/GenerateSedimentaryDetailLayers.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <mutex>
#include <span>

namespace derivean::render::world {
namespace {

[[nodiscard]] SurfaceDetailHeightField generateGeologicalLayerField(std::uint32_t layerIndex) {
    switch (layerIndex) {
    case graniteGneissDetailLayerIndex:
        return generateGraniteGneissDetailField();
    case stratifiedSandstoneDetailLayerIndex:
        return generateStratifiedSandstoneDetailField();
    case columnarBasaltDetailLayerIndex:
        return generateColumnarBasaltDetailField();
    case karstLimestoneDetailLayerIndex:
        return generateKarstLimestoneDetailField();
    case talusScreeClastsDetailLayerIndex:
        return generateTalusScreeClastsDetailField();
    case soilLoamTurfDetailLayerIndex:
        return generateSoilLoamTurfDetailField();
    case snowSastrugiSandRipplesDetailLayerIndex:
    default:
        return generateSnowSastrugiSandRipplesDetailField();
    }
}

[[nodiscard]] SurfaceDetailTextureData generateAllSurfaceDetailTextureData(core::WorkQueue* workQueue) {
    SurfaceDetailTextureData textureData{};
    textureData.widthTexels = surfaceDetailTextureWidthTexels;
    textureData.heightTexels = surfaceDetailTextureHeightTexels;
    textureData.layerCount = surfaceDetailTextureLayerCount;
    textureData.mipLevelCount = surfaceDetailTextureMipLevelCount;
    textureData.normalHeightCavityLayerMipBytes.resize(surfaceDetailTextureSliceCount);
    textureData.materialDetailLayerMipBytes.resize(surfaceDetailTextureSliceCount);

    const auto bakeSingleLayer = [&](std::size_t layerIndex) {
        const SurfaceDetailHeightField layerField =
            generateGeologicalLayerField(static_cast<std::uint32_t>(layerIndex));
        const std::size_t firstSliceIndex = layerIndex * surfaceDetailTextureMipLevelCount;
        const std::span<std::vector<std::uint8_t>> normalHeightSlices(
            textureData.normalHeightCavityLayerMipBytes.data() + firstSliceIndex, surfaceDetailTextureMipLevelCount);
        const std::span<std::vector<std::uint8_t>> materialSlices(
            textureData.materialDetailLayerMipBytes.data() + firstSliceIndex, surfaceDetailTextureMipLevelCount);
        bakeSurfaceDetailLayerMips(layerField, textureData.widthTexels, textureData.heightTexels,
                                   textureData.mipLevelCount, normalHeightSlices, materialSlices);
    };

    if (workQueue != nullptr) {
        workQueue->runBatch(surfaceDetailTextureLayerCount, bakeSingleLayer);
    } else {
        for (std::size_t layerIndex = 0U; layerIndex < surfaceDetailTextureLayerCount; ++layerIndex) {
            bakeSingleLayer(layerIndex);
        }
    }
    return textureData;
}

} // namespace

const SurfaceDetailTextureData& acquireSharedSurfaceDetailTextureData(core::WorkQueue* workQueue) {
    static std::once_flag initializationFlag;
    static SurfaceDetailTextureData sharedDetailData{};
    std::call_once(initializationFlag, [&]() {
        sharedDetailData = generateAllSurfaceDetailTextureData(workQueue);
    });
    return sharedDetailData;
}

} // namespace derivean::render::world

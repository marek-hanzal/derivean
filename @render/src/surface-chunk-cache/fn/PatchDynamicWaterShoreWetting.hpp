#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCellInternal.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace derivean::render::world {

// Evaluates Pass 1 solid roof temperature/optical and albedo words for a statically-dry shoreline sample that is
// dynamically flooded or capillary-swashed by live water flow, without touching static geometry, walls, or skirts.
[[nodiscard]] inline bool evaluateDynamicShoreWettedOpaqueCell(const DynamicFlowCellTemplate& flowTemplate,
                                                               const SampledSurfaceCell& staticOpaqueCell,
                                                               const TranslucentWaterSample& dynamicWaterSample,
                                                               SampledSurfaceCell& wettedCellOut) noexcept {
    if (flowTemplate.oceanSurfaceDecomposition.hasWater) {
        return false;
    }
    if (dynamicWaterSample.hasWater) {
        wettedCellOut = resolveOpaquePassSolidCellForTranslucentWater(
            staticOpaqueCell, flowTemplate.baseElevationMeters, dynamicWaterSample, false);
        return true;
    }
    if (!dynamicWaterSample.hasNearbyWaterSurface ||
        !(flowTemplate.baseElevationMeters < dynamicWaterSample.liquidWaterElevationMeters + 0.65)) {
        return false;
    }
    PackedAlbedoCache albedoCache{};
    wettedCellOut = detail::makeDryAboveWaterlineBeachCell(
        flowTemplate, flowTemplate.baseElevationMeters, dynamicWaterSample.liquidWaterElevationMeters, false,
        dynamicWaterSample.waterTemperatureKelvin, static_cast<double>(flowTemplate.blendWeight), albedoCache);
    return wettedCellOut.packedMatteAlbedo != staticOpaqueCell.packedMatteAlbedo ||
           packSampledCellTemperatureWord(wettedCellOut) != packSampledCellTemperatureWord(staticOpaqueCell);
}

// Reuses cached Pass 1 static walls, seam skirts, gaps, and corner elevations verbatim while writing only updated
// roof temperature/optical and albedo words for a dynamically wetted 4 m shoreline voxel chunk.
inline void writePatchedDynamicShoreVoxelOpaquePass(CachedSurfaceChunkGeometry& output, glm::vec4 chunk,
                                                    const CachedDynamicWaterVoxelOpaquePass& staticPass,
                                                    const SampledChunkCells& patchedCells) {
    output.heightfieldRoofWords.clear();
    output.gapWords = staticPass.opaqueGeometry.gapWords;
    output.wallWords = staticPass.opaqueGeometry.wallWords;
    if (staticPass.opaqueGeometry.roofKind == SurfaceChunkRoofKind::Mixed &&
        staticPass.opaqueGeometry.mixedRoofWords.size() == mixedSurfaceChunkDrawWords) {
        output.roofKind = SurfaceChunkRoofKind::Mixed;
        output.mixedRoofWords = staticPass.opaqueGeometry.mixedRoofWords;
        constexpr std::size_t temperatureWordOffset = 1U + waterVoxelRoofCellWords;
        constexpr std::size_t albedoWordOffset = temperatureWordOffset + waterVoxelRoofCellWords;
        for (std::size_t wordIndex = 0U; wordIndex < waterVoxelRoofCellWords; ++wordIndex) {
            const std::size_t base = wordIndex * 4U;
            output.mixedRoofWords[temperatureWordOffset + wordIndex] = {
                packSampledCellTemperatureWord(patchedCells[base]),
                packSampledCellTemperatureWord(patchedCells[base + 1U]),
                packSampledCellTemperatureWord(patchedCells[base + 2U]),
                packSampledCellTemperatureWord(patchedCells[base + 3U]),
            };
            output.mixedRoofWords[albedoWordOffset + wordIndex] = {
                resolveSampledCellPackedAlbedo(patchedCells[base]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 1U]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 2U]),
                resolveSampledCellPackedAlbedo(patchedCells[base + 3U]),
            };
        }
        return;
    }

    const SampledSurfaceCell& firstCell = patchedCells.front();
    const float firstTemperatureWord = packSampledCellTemperatureWord(firstCell);
    const float firstAlbedoWord = resolveSampledCellPackedAlbedo(firstCell);
    bool allUniform = true;
    for (std::size_t cellIndex = 1U; cellIndex < patchedCells.size(); ++cellIndex) {
        if (packSampledCellTemperatureWord(patchedCells[cellIndex]) != firstTemperatureWord ||
            resolveSampledCellPackedAlbedo(patchedCells[cellIndex]) != firstAlbedoWord) {
            allUniform = false;
            break;
        }
    }
    if (allUniform) {
        output.roofKind = staticPass.opaqueGeometry.roofKind;
        output.uniformRoofWords = staticPass.opaqueGeometry.uniformRoofWords;
        output.uniformRoofWords[1U].y = firstTemperatureWord;
        output.uniformRoofWords[1U].z = firstAlbedoWord;
        output.mixedRoofWords.clear();
        return;
    }

    output.roofKind = SurfaceChunkRoofKind::Mixed;
    output.mixedRoofWords.clear();
    output.mixedRoofWords.reserve(mixedSurfaceChunkDrawWords);
    output.mixedRoofWords.push_back(chunk);
    const auto appendCellScalars = [&](auto&& readScalar) {
        for (std::size_t cellIndex = 0U; cellIndex < patchedCells.size(); cellIndex += 4U) {
            output.mixedRoofWords.emplace_back(
                readScalar(patchedCells[cellIndex]), readScalar(patchedCells[cellIndex + 1U]),
                readScalar(patchedCells[cellIndex + 2U]), readScalar(patchedCells[cellIndex + 3U]));
        }
    };
    appendCellScalars([](const SampledSurfaceCell& cell) noexcept {
        return static_cast<float>(engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(cell.column));
    });
    appendCellScalars(packSampledCellTemperatureWord);
    appendCellScalars(resolveSampledCellPackedAlbedo);
    const auto& cornerElevations = staticPass.opaqueContinuousGrid.cornerElevationsMeters;
    for (std::size_t wordIndex = 0U; wordIndex < heightfieldPaddedElevationWords; ++wordIndex) {
        const std::size_t base = wordIndex * 4U;
        output.mixedRoofWords.emplace_back(cornerElevations[base], cornerElevations[base + 1U],
                                           cornerElevations[base + 2U], cornerElevations[base + 3U]);
    }
}

} // namespace derivean::render::world

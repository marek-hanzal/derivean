#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"

#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricAmbientOcclusion.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBrickHermiteGrid.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBrickPostProcess.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceVolumetricTerrain {

VolumetricTerrainBrickMesh buildVolumetricTerrainBrickMesh(const VolumetricTerrainColumnGrid& columnGrid,
                                                           const VolumetricTerrainBrickKey& key,
                                                           bool geometryOnlyForCollision) {
    VolumetricTerrainBrickMesh brickMesh{.key = key, .empty = true, .valid = false};
    if (!columnGrid.valid || key.brickEdgeMeters == 0U || key.brickEdgeMeters != columnGrid.brickEdgeMeters ||
        key.originEastMeters != columnGrid.originEastMeters || key.originSouthMeters != columnGrid.originSouthMeters) {
        return brickMesh;
    }
    brickMesh.valid = true;

    // O(1) sparse vertical culling: reject pure-air or pure-solid vertical slabs before touching any 3D grid memory.
    const double brickMinimumElevation = static_cast<double>(key.originElevationMeters) - columnGrid.voxelSpacingMeters;
    const double brickMaximumElevation = static_cast<double>(key.originElevationMeters) +
                                         static_cast<double>(key.brickEdgeMeters) + columnGrid.voxelSpacingMeters;
    if (brickMinimumElevation > columnGrid.maximumEnvelopeElevationMeters ||
        brickMaximumElevation < columnGrid.minimumEnvelopeElevationMeters) {
        return brickMesh;
    }

    // Thread-local scratch buffers avoid >1.1 MB per-brick heap/stack zero-init churn on worker threads.
    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    constexpr std::size_t horizontalCornerTotal =
        static_cast<std::size_t>(cornerCount) * static_cast<std::size_t>(cornerCount);
    constexpr std::size_t totalCorners = horizontalCornerTotal * static_cast<std::size_t>(cornerCount);
    thread_local dualContouring::HermiteSampledGrid scratchHermiteGrid{};
    thread_local std::array<detail::PreparedVolumetricColumn, horizontalCornerTotal> scratchPreparedColumns{};
    thread_local std::array<float, totalCorners> scratchCornerDistancesFloat{};
    thread_local detail::StratigraphicWaveTable scratchStrataTable{};

    if (!detail::sampleVolumetricBrickHermiteGridInto(columnGrid, key, scratchHermiteGrid, scratchPreparedColumns,
                                                      scratchCornerDistancesFloat, scratchStrataTable)) {
        return brickMesh;
    }

    const dualContouring::DualContouringMesh rawMesh = dualContouring::extractDualContouringMesh(scratchHermiteGrid);
    if (rawMesh.vertices.empty() || rawMesh.triangleIndices.empty()) {
        return brickMesh;
    }

    brickMesh.vertices.reserve(rawMesh.vertices.size());
    brickMesh.triangleIndices = rawMesh.triangleIndices;
    float minimumElevation = std::numeric_limits<float>::infinity();
    float maximumElevation = -std::numeric_limits<float>::infinity();

    const double inverseSpacing = 1.0 / columnGrid.voxelSpacingMeters;
    const double apronOriginEast = static_cast<double>(key.originEastMeters) -
                                   static_cast<double>(volumetricBrickApronCells) * columnGrid.voxelSpacingMeters;
    const double apronOriginSouth = static_cast<double>(key.originSouthMeters) -
                                    static_cast<double>(volumetricBrickApronCells) * columnGrid.voxelSpacingMeters;

    for (const dualContouring::DualContouringVertex& rawVertex : rawMesh.vertices) {
        if (geometryOnlyForCollision) {
            brickMesh.vertices.push_back(VolumetricTerrainVertex{
                .positionChartMeters = rawVertex.positionMeters,
                .unitNormal = rawVertex.unitNormal,
            });
            minimumElevation = std::min(minimumElevation, rawVertex.positionMeters.y);
            maximumElevation = std::max(maximumElevation, rawVertex.positionMeters.y);
            continue;
        }
        const glm::dvec3 positionMeters = glm::dvec3(rawVertex.positionMeters);
        const glm::dvec3 unitNormal = glm::dvec3(rawVertex.unitNormal);
        const double scaledX = std::clamp((positionMeters.x - apronOriginEast) * inverseSpacing, 0.0,
                                          static_cast<double>(cornerCount - 1U));
        const double scaledZ = std::clamp((positionMeters.z - apronOriginSouth) * inverseSpacing, 0.0,
                                          static_cast<double>(cornerCount - 1U));
        const auto cellIndexX = std::min<std::uint32_t>(static_cast<std::uint32_t>(scaledX), cornerCount - 2U);
        const auto cellIndexZ = std::min<std::uint32_t>(static_cast<std::uint32_t>(scaledZ), cornerCount - 2U);
        const double fractionX = scaledX - static_cast<double>(cellIndexX);
        const double fractionZ = scaledZ - static_cast<double>(cellIndexZ);
        const std::uint32_t nearestX = fractionX >= 0.5 ? (cellIndexX + 1U) : cellIndexX;
        const std::uint32_t nearestZ = fractionZ >= 0.5 ? (cellIndexZ + 1U) : cellIndexZ;
        const std::size_t nearestSlot = static_cast<std::size_t>(nearestZ) * cornerCount + nearestX;
        const std::size_t lowerRowOffset = static_cast<std::size_t>(cellIndexZ) * cornerCount + cellIndexX;
        const std::size_t upperRowOffset = lowerRowOffset + cornerCount;
        const double weightZeroZero = (1.0 - fractionX) * (1.0 - fractionZ);
        const double weightOneZero = fractionX * (1.0 - fractionZ);
        const double weightZeroOne = (1.0 - fractionX) * fractionZ;
        const double weightOneOne = fractionX * fractionZ;
        const detail::PreparedVolumetricColumn& preparedZeroZero = scratchPreparedColumns[lowerRowOffset];
        const detail::PreparedVolumetricColumn& preparedOneZero = scratchPreparedColumns[lowerRowOffset + 1U];
        const detail::PreparedVolumetricColumn& preparedZeroOne = scratchPreparedColumns[upperRowOffset];
        const detail::PreparedVolumetricColumn& preparedOneOne = scratchPreparedColumns[upperRowOffset + 1U];
        detail::PreparedVolumetricColumn prepared = scratchPreparedColumns[nearestSlot];
        detail::mergeStratifiedTilePointers(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                            preparedZeroZero.stratifiedContinuumTiles,
                                            preparedZeroZero.stratifiedContinuumTileCount);
        detail::mergeStratifiedTilePointers(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                            preparedOneZero.stratifiedContinuumTiles,
                                            preparedOneZero.stratifiedContinuumTileCount);
        detail::mergeStratifiedTilePointers(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                            preparedZeroOne.stratifiedContinuumTiles,
                                            preparedZeroOne.stratifiedContinuumTileCount);
        detail::mergeStratifiedTilePointers(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                            preparedOneOne.stratifiedContinuumTiles,
                                            preparedOneOne.stratifiedContinuumTileCount);
        prepared.planetFixedSurfaceMeters = weightZeroZero * preparedZeroZero.planetFixedSurfaceMeters +
                                            weightOneZero * preparedOneZero.planetFixedSurfaceMeters +
                                            weightZeroOne * preparedZeroOne.planetFixedSurfaceMeters +
                                            weightOneOne * preparedOneOne.planetFixedSurfaceMeters;
        const glm::dvec3 blendedDirection = weightZeroZero * preparedZeroZero.surfaceDirectionUnit +
                                            weightOneZero * preparedOneZero.surfaceDirectionUnit +
                                            weightZeroOne * preparedZeroOne.surfaceDirectionUnit +
                                            weightOneOne * preparedOneOne.surfaceDirectionUnit;
        const double directionLength = glm::length(blendedDirection);
        if (directionLength > 1.0e-12) {
            prepared.surfaceDirectionUnit = blendedDirection / directionLength;
        }
        prepared.solidBedElevationMeters = weightZeroZero * preparedZeroZero.solidBedElevationMeters +
                                           weightOneZero * preparedOneZero.solidBedElevationMeters +
                                           weightZeroOne * preparedZeroOne.solidBedElevationMeters +
                                           weightOneOne * preparedOneOne.solidBedElevationMeters;
        prepared.beddingDipOffsetMeters = weightZeroZero * preparedZeroZero.beddingDipOffsetMeters +
                                          weightOneZero * preparedOneZero.beddingDipOffsetMeters +
                                          weightZeroOne * preparedZeroOne.beddingDipOffsetMeters +
                                          weightOneOne * preparedOneOne.beddingDipOffsetMeters;
        prepared.clayCrackCarveFraction = weightZeroZero * preparedZeroZero.clayCrackCarveFraction +
                                          weightOneZero * preparedOneZero.clayCrackCarveFraction +
                                          weightZeroOne * preparedZeroOne.clayCrackCarveFraction +
                                          weightOneOne * preparedOneOne.clayCrackCarveFraction;
        prepared.glacierCrevasseFraction = weightZeroZero * preparedZeroZero.glacierCrevasseFraction +
                                           weightOneZero * preparedOneZero.glacierCrevasseFraction +
                                           weightZeroOne * preparedZeroOne.glacierCrevasseFraction +
                                           weightOneOne * preparedOneOne.glacierCrevasseFraction;
        prepared.tectonicFoldWarpMeters = weightZeroZero * preparedZeroZero.tectonicFoldWarpMeters +
                                          weightOneZero * preparedOneZero.tectonicFoldWarpMeters +
                                          weightZeroOne * preparedZeroOne.tectonicFoldWarpMeters +
                                          weightOneOne * preparedOneOne.tectonicFoldWarpMeters;

        const VolumetricTerrainMatterSample matter = evaluateVolumetricTerrainMatterPrepared(
            columnGrid.cornerColumns[nearestSlot], prepared, positionMeters, unitNormal,
            scratchStrataTable.valid ? &scratchStrataTable : nullptr);
        const float bakedOcclusion = detail::evaluateBakedVolumetricAmbientOcclusionFast(
            scratchCornerDistancesFloat.data(), scratchHermiteGrid.specification, rawVertex.positionMeters,
            rawVertex.unitNormal);

        brickMesh.vertices.push_back(VolumetricTerrainVertex{
            .positionChartMeters = rawVertex.positionMeters,
            .unitNormal = rawVertex.unitNormal,
            .linearAlbedoRgb = matter.mineralogyAlbedoRgb,
            .surfaceTemperatureKelvin = matter.surfaceTemperatureKelvin,
            .bakedVolumetricOcclusion = bakedOcclusion,
            .roughness = matter.roughness,
            .wetness = matter.wetness,
            .stratigraphicBandPhase = matter.stratigraphicBandPhase,
            .primaryMatterClass = matter.primaryMatterClass,
            .secondaryMatterClass = matter.secondaryMatterClass,
            .secondaryMatterBlend = matter.secondaryMatterBlend,
            .authoritativeMoltenPlate = matter.authoritativeMoltenPlate,
        });
        minimumElevation = std::min(minimumElevation, rawVertex.positionMeters.y);
        maximumElevation = std::max(maximumElevation, rawVertex.positionMeters.y);
    }

    brickMesh.minimumElevationMeters = std::isfinite(minimumElevation) ? minimumElevation : 0.0f;
    brickMesh.maximumElevationMeters = std::isfinite(maximumElevation) ? maximumElevation : 0.0f;
    if (key.coarseEdgesMask != 0U) {
        detail::projectAndSealCoarseNeighborBoundaries(key, scratchHermiteGrid, columnGrid, brickMesh);
    }
    brickMesh.empty = brickMesh.triangleIndices.empty();
    return brickMesh;
}

VolumetricTerrainBrickMesh buildVolumetricTerrainBrickMesh(const surfaceExplorer::SurfaceExplorer& explorer,
                                                           const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                           double radiusMeters, const VolumetricTerrainBrickKey& key,
                                                           const surfaceExplorer::SurfaceRelief* liveRelief) {
    const VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, planetary, radiusMeters, key.originEastMeters,
                                          key.originSouthMeters, key.brickEdgeMeters, liveRelief);
    return buildVolumetricTerrainBrickMesh(columnGrid, key);
}

} // namespace derivean::engine::surfaceVolumetricTerrain

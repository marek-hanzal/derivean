#pragma once

#include <cstdint>

namespace derivean::terrain::meso_evolution {

// Fixed vertical bias applied when feeding signed planetary elevations [-11,000 m .. +10,000 m] into the
// positive-elevation GPU MesoSurfaceEvolutionPipeline so all 11 physical operators execute with ~1 mm FP32 precision
// and zero negative-elevation clamping while preserving bit-identical @catalog behavior.
inline constexpr float planetaryMesoElevationBiasMeters = 12000.0F;

// Live world-locked 2x2 planetary Meso tile pool dimensions (20 km x 20 km active window around observer).
inline constexpr float liveMesoTileInnerSpanMeters = 10000.0F;
inline constexpr float liveMesoTileHaloMeters = 1024.0F;
inline constexpr float liveMesoTileTotalSpanMeters = liveMesoTileInnerSpanMeters + 2.0F * liveMesoTileHaloMeters;
inline constexpr float liveMesoTileCrossBlendWidthMeters = 512.0F;
inline constexpr float liveMesoTileCrossBlendHalfWidthMeters = 0.5F * liveMesoTileCrossBlendWidthMeters;
inline constexpr float liveMesoPoolOuterFadeWidthMeters = 1024.0F;

// Coarse CPU planetary seed grid sampled on core::WorkQueue and bicubic-upsampled to 2048x2048 on GPU.
// World-locked 100.0 m exact lattice spacing guarantees 100 cells == 10,000.0 m tile stride, so adjacent tiles share
// 28 bit-identical overlap seed columns/rows (2,700 m span > 2,048 m GPU halo + 326 m Catmull-Rom stencil margin).
inline constexpr std::uint32_t liveMesoSeedGridDimension = 128U;
inline constexpr float liveMesoSeedGridSpacingMeters = 100.0F;
inline constexpr float liveMesoSeedGridSpanMeters =
    static_cast<float>(liveMesoSeedGridDimension - 1U) * liveMesoSeedGridSpacingMeters;
inline constexpr std::uint32_t liveMesoSeedGridInnerStrideCells = 100U;
inline constexpr std::uint32_t liveMesoTileSlotCount = 4U;
inline constexpr std::uint32_t liveMesoElevationDimension = 2048U;
inline constexpr std::uint32_t liveMesoMaskDimension = 1024U;
inline constexpr std::uint32_t liveMesoReadbackDimension = 64U;
inline constexpr std::uint32_t liveMesoClipmapAffectedRingCount = 7U;
inline constexpr std::uint32_t liveMesoClipmapDirtyBitmaskWordCount =
    (liveMesoClipmapAffectedRingCount * 128U * 128U + 31U) / 32U;
inline constexpr std::uint32_t liveMesoReadbackBufferBytes =
    liveMesoReadbackDimension * liveMesoReadbackDimension * 16U;
inline constexpr std::uint32_t liveMesoAsyncReadbackRingSlotCount = 3U;
inline constexpr std::uint32_t liveMesoAsyncReadbackRingBufferBytes =
    liveMesoTileSlotCount * liveMesoReadbackBufferBytes;
inline constexpr std::uint32_t liveMesoDirtyBitmaskBufferBytes = liveMesoClipmapDirtyBitmaskWordCount * 4U;
inline constexpr std::uint32_t liveMesoSeedElevationUploadBytes =
    liveMesoSeedGridDimension * liveMesoSeedGridDimension * 4U;
inline constexpr std::uint32_t liveMesoSeedMasksUploadBytes =
    liveMesoSeedGridDimension * liveMesoSeedGridDimension * 4U;
inline constexpr std::uint32_t liveMesoOperatorWeightsLayerUploadBytes =
    liveMesoSeedGridDimension * liveMesoSeedGridDimension * 4U;
inline constexpr std::uint32_t liveMesoOperatorWeightsTotalUploadBytes = liveMesoOperatorWeightsLayerUploadBytes * 3U;

} // namespace derivean::terrain::meso_evolution

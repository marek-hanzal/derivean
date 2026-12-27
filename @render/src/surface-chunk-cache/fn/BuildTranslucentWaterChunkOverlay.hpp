#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

// Clamps abyssal Pass 1 seabed depth below waterline so deep oceans stay well within reversed-Z precision while
// smoothly blending seabed albedo to abyssal scatter across [40, 64] m (single owner in @engine volumetric constants).
inline constexpr double maximumOpaqueSeabedDepthBelowWaterMeters =
    engine::surfaceVolumetricTerrain::volumetricOpaqueSeabedMaximumDepthMeters;
inline constexpr double abyssalSeabedAlbedoBlendStartDepthMeters =
    engine::surfaceVolumetricTerrain::volumetricAbyssalSeabedBlendStartDepthMeters;
inline constexpr float floatingSeaIceOpaquePassThreshold =
    engine::surfaceVolumetricTerrain::volumetricConsolidatedSeaIceThreshold;
inline constexpr float consolidatedSeaIceOpaquePassConcentrationThreshold = 0.12f;
inline constexpr float consolidatedSeaIceOpaquePassBlendThreshold = 0.15f;
inline constexpr glm::vec3 deepOceanAbyssalScatterRgb =
    engine::surfaceVolumetricTerrain::volumetricDeepOceanAbyssalScatterRgb;

// Continuous 4..32 m heightfield chunks carrying consolidated floating sea ice stay on the combined Pass 1 water+ice
// path so dense floes and leads share one flat waterline without seabed plunge curtains, while marginal trace ice tails
// (< 0.12 concentration and < 0.15 floe blend) stay on Pass 2 instead of flipping an entire chunk across a 64 m step.
[[nodiscard]] inline bool isFloatingSeaIceHeightfieldSample(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& ocean) noexcept {
    return ocean.hasWater && (ocean.seaIceBlendWeight >= consolidatedSeaIceOpaquePassBlendThreshold ||
                              ocean.seaIceConcentrationFraction >= consolidatedSeaIceOpaquePassConcentrationThreshold);
}

[[nodiscard]] inline bool scanHeightfieldTemplatesForFloatingSeaIce(
    std::span<const DynamicFlowCellTemplate> paddedTemplates) noexcept {
    for (std::size_t paddedRow = 1U; paddedRow <= heightfieldVerticesPerSide; ++paddedRow) {
        for (std::size_t paddedColumn = 1U; paddedColumn <= heightfieldVerticesPerSide; ++paddedColumn) {
            const auto& ocean =
                paddedTemplates[paddedRow * heightfieldPaddedVerticesPerSide + paddedColumn].oceanSurfaceDecomposition;
            if (isFloatingSeaIceHeightfieldSample(ocean)) {
                return true;
            }
        }
    }
    return false;
}

[[nodiscard]] inline float evaluateFarFieldWaveExposureBaseline(float oceanSignificantWaveHeightMeters) noexcept {
    if (!std::isfinite(oceanSignificantWaveHeightMeters) || oceanSignificantWaveHeightMeters <= 0.02f) {
        return 0.0f;
    }
    if (oceanSignificantWaveHeightMeters >= 0.25f) {
        return 1.0f;
    }
    const float normalized = (oceanSignificantWaveHeightMeters - 0.02f) / (0.25f - 0.02f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

[[nodiscard]] TranslucentWaterSample makeTranslucentWaterSampleFromDecomposition(
    const engine::surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& decomposition, double fallbackElevationMeters,
    float surfaceTemperatureKelvin, glm::vec3 fallbackAlbedoRgb, float breakingFoamFraction = 0.0f) noexcept;

[[nodiscard]] double computeClampedOpaqueSeabedElevationMeters(double solidBedElevationMeters,
                                                               double stillWaterReferenceElevationMeters,
                                                               double liquidWaterElevationMeters) noexcept;

[[nodiscard]] double resolveOpaquePassElevationForTranslucentWater(double originalElevationMeters,
                                                                   const TranslucentWaterSample& waterSample) noexcept;

// Converts a sampled surface cell into its Pass 1 opaque solid cell:
// - Dry cells return untouched.
// - Floating sea-ice floes (effectiveSeaIceBlend >= 0.5) emit a crisp solid ice top.
// - Open liquid water cells lower to the Lekner-Dorf wetted seabed (clamped to -64 m below waterline) with
//   liquidWaterFraction = 0.0.
[[nodiscard]] SampledSurfaceCell resolveOpaquePassSolidCellForTranslucentWater(
    const SampledSurfaceCell& originalCell, double originalElevationMeters, const TranslucentWaterSample& waterSample,
    double* opaqueElevationMetersOut = nullptr) noexcept;

[[nodiscard]] SampledSurfaceCell resolveOpaquePassCellFromMaterialSample(
    const engine::surfaceExplorer::SurfaceMaterialSample& materialSample, double originalElevationMeters,
    TranslucentWaterSample* waterSampleOut = nullptr, double* opaqueElevationMetersOut = nullptr) noexcept;

void recordTranslucentWaterGridSample(TranslucentWaterChunkGrid& gridInOut, std::size_t paddedRow,
                                      std::size_t paddedColumn, const TranslucentWaterSample& waterSample) noexcept;

// Resolves the finalized 19x19 padded pure continuous liquid water elevations and returns the fallback elevation (m).
[[nodiscard]] float resolveFinalizedTranslucentWaterElevations(
    const TranslucentWaterChunkGrid& waterGrid,
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U>& finalizedElevationsOut,
    float fallbackElevationOverrideMeters = 0.0f, bool hasFallbackElevationOverride = false) noexcept;

void appendPackedWaterScalarWords(std::vector<glm::vec4>& destinationOut, const float* scalarValues,
                                  std::size_t wordCount);

// Emits a 202-word Pass 2 pure continuous liquid water chunk record when the chunk contains water, or clears
// destinationOut to 0 bytes when completely dry. Sets hasDryShorelineVertexOut when any interior vertex has
// waterPresenceWeight < 0.995 so pure-water chunks route to the discard-free Early-Z interior pipeline.
void bakeWaterSurfaceChunkWords(std::vector<glm::vec4>& destinationOut, glm::vec4 chunk,
                                const TranslucentWaterChunkGrid& waterGrid, bool* hasDryShorelineVertexOut = nullptr);

} // namespace derivean::render::world

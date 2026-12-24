#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterChunkGrid.hpp"
#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

#include <cstddef>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

// Clamps abyssal Pass 1 seabed depth below waterline so deep oceans never emit multi-kilometer vertical walls under
// floating sea-ice floes or coastal cliffs while smoothly blending seabed albedo to abyssal scatter across [40, 64] m.
inline constexpr double maximumOpaqueSeabedDepthBelowWaterMeters = 64.0;
inline constexpr double abyssalSeabedAlbedoBlendStartDepthMeters = 40.0;
inline constexpr float floatingSeaIceOpaquePassThreshold = 0.5f;
inline constexpr glm::vec3 deepOceanAbyssalScatterRgb{0.0022f, 0.0105f, 0.0260f};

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
// - Floating sea-ice floes (effectiveSeaIceBlend >= 0.5) emit a crisp solid ice top and, when emitFloatingIceKeelGap
//   is true on 4 m voxel chunks, a real 3D submerged Archimedes ice keel gap down to -seaIceDraftMeters.
// - Open liquid water cells lower to the Lekner-Dorf wetted seabed (clamped to -64 m below waterline) with
//   liquidWaterFraction = 0.0 and continuousWaterMesh = false.
[[nodiscard]] SampledSurfaceCell resolveOpaquePassSolidCellForTranslucentWater(
    const SampledSurfaceCell& originalCell, double originalElevationMeters, const TranslucentWaterSample& waterSample,
    bool emitFloatingIceKeelGap, double* opaqueElevationMetersOut = nullptr) noexcept;

[[nodiscard]] SampledSurfaceCell resolveOpaquePassCellFromMaterialSample(
    const engine::surfaceExplorer::SurfaceMaterialSample& materialSample, double originalElevationMeters,
    bool includeStratigraphy, bool emitFloatingIceKeelGap, TranslucentWaterSample* waterSampleOut = nullptr,
    double* opaqueElevationMetersOut = nullptr) noexcept;

void recordTranslucentWaterGridSample(TranslucentWaterChunkGrid& gridInOut, std::size_t paddedRow,
                                      std::size_t paddedColumn, const TranslucentWaterSample& waterSample) noexcept;

void recordTranslucentWaterInteriorCellPresence(TranslucentWaterChunkGrid& gridInOut, std::size_t cellRow,
                                                std::size_t cellColumn,
                                                const TranslucentWaterSample& waterSample) noexcept;

// Resolves the finalized 19x19 padded pure continuous liquid water elevations and returns the fallback elevation (m).
[[nodiscard]] float resolveFinalizedTranslucentWaterElevations(
    const TranslucentWaterChunkGrid& waterGrid,
    std::array<float, TranslucentWaterChunkGrid::paddedCornerCount + 3U>& finalizedElevationsOut,
    float fallbackElevationOverrideMeters = 0.0f, bool hasFallbackElevationOverride = false) noexcept;

void appendPackedWaterScalarWords(std::vector<glm::vec4>& destinationOut, const float* scalarValues,
                                  std::size_t wordCount);

// Emits a 165-word Pass 2 pure continuous liquid water chunk record when the chunk contains water, or clears
// destinationOut to 0 bytes when completely dry. Sets hasDryShorelineVertexOut when any interior vertex has
// waterPresenceWeight < 0.995 so pure-water chunks route to the discard-free Early-Z interior pipeline.
void bakeWaterSurfaceChunkWords(std::vector<glm::vec4>& destinationOut, glm::vec4 chunk,
                                const TranslucentWaterChunkGrid& waterGrid, bool* hasDryShorelineVertexOut = nullptr);

// Lowers floating sea-ice perimeter continuous corners touching any open-water corner in the symmetric 3x3
// neighborhood of the 19x19 padded grid down to the adjacent open-water elevation (-5 cm below waterline) so
// submerged open-water seabed cells never pull dark abyssal triangles above Pass 2 water at morph -> 1 (55-60 m).
void lowerSeaIceBoundaryMixedChunkCorners(SurfaceChunkContinuousGrid& continuousGridInOut,
                                          const TranslucentWaterChunkGrid& waterGrid) noexcept;

} // namespace derivean::render::world

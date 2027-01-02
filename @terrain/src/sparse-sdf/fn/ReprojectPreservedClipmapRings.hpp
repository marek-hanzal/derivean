#pragma once

#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/ColumnContextSpatialEnvelopeTile.hpp"
#include "sparse-sdf/schema/DirtyClipmapBufferSpan.hpp"
#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/PreviousChartFrameBasis.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::terrain::sparseSdf::detail {

[[nodiscard]] bool tryShiftPreservedClipmapRingOrigins(ColumnContextClipmapState& clipmapState,
                                                       std::uint32_t minimumActiveRing,
                                                       const PreviousChartFrameBasis& previousBasis,
                                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                       double planetRadiusMeters) noexcept;

void reprojectPreservedClipmapRing(ColumnContextClipmapState& clipmapState, std::uint32_t ringIndex,
                                   std::int32_t targetOriginX, std::int32_t targetOriginZ,
                                   const PreviousChartFrameBasis& previousBasis,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                   std::span<GpuColumnContextCell> previousRingSnapshot,
                                   std::span<ColumnContextSpatialEnvelopeTile> previousMortonEnvelopeTileSnapshot,
                                   std::vector<DirtyClipmapBufferSpan>& dirtySpansOut);

} // namespace derivean::terrain::sparseSdf::detail

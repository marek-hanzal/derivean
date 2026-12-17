#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

void bakeContinuousHeightfieldChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, std::uint32_t hintSeed,
                                    const engine::surfaceExplorer::SurfaceRelief& relief,
                                    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                    bool usesLocalFlow, const ChunkMagmaCrustContext* magmaCrustOverride = nullptr);

void appendHeightfieldSeamSkirt(std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
                                const SurfaceBorderSideDescriptor& descriptor, const SampledChunkCells* cells,
                                const SampledSurfaceCell* uniformCell,
                                const engine::surfaceExplorer::SurfaceRelief& relief,
                                const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                bool usesLocalFlow, std::uint32_t& hintTriangleIndex,
                                const SurfaceChunkContinuousGrid* continuousGrid = nullptr,
                                engine::surfaceExplorer::PlanetaryCascadeTileFootprint* tileFootprint = nullptr,
                                const ChunkMagmaCrustContext* magmaCrustOverride = nullptr);

} // namespace derivean::render::world

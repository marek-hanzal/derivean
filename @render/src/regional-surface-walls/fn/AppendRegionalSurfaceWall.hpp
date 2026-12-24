#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] std::uint32_t readSurfaceWallVertexStitchBits(unsigned coarseEdges, glm::ivec2 vertex) noexcept;

void appendSlopedSurfaceWallPacked(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start,
                                   glm::ivec2 end, float startLowerMeters, float endLowerMeters, float startUpperMeters,
                                   float endUpperMeters, float packedTemperatureAndAttributes, float packedMatteAlbedo,
                                   bool insideOverhangCavity = false, const glm::vec4* geomorphWord = nullptr,
                                   bool permanentWaterClosureSkirt = false);

// The start and end follow one exposed cell edge, oriented toward the empty side.
void appendRegionalSurfaceWallPacked(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start,
                                     glm::ivec2 end, double lowerElevationMeters, double upperElevationMeters,
                                     float packedTemperatureAndAttributes, float packedMatteAlbedo,
                                     bool insideOverhangCavity = false, const glm::vec4* geomorphWord = nullptr);

void appendRegionalSurfaceWall(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               double lowerElevationMeters, double upperElevationMeters,
                               float surfaceTemperatureKelvin = 0.0f,
                               glm::vec3 matteAlbedoRgb = {0.14f, 0.125f, 0.105f}, float cavityOcclusion = 0.0f);

void appendExposedSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               const SampledSurfaceCell& inside, const SampledSurfaceCell& outside);

void appendInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk, const SampledChunkCells& cells);

} // namespace derivean::render::world

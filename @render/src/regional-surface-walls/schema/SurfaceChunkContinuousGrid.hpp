#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Continuous corner elevation grid (17x17 for 16x16 cell chunks) shared between fine voxel roof
// geomorphing, riser wall geomorphing, and adjacent continuous heightfield chunks.
struct SurfaceChunkContinuousGrid {
    std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U> cornerElevationsMeters{};
    float spacingMeters = 0.25f;

    [[nodiscard]] float readCornerElevationMeters(glm::ivec2 corner) const noexcept {
        constexpr int maximumIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
        const int clampedColumn = std::clamp(corner.x, 0, maximumIndex);
        const int clampedRow = std::clamp(corner.y, 0, maximumIndex);
        return cornerElevationsMeters[static_cast<std::size_t>(clampedRow) * heightfieldVerticesPerSide +
                                      static_cast<std::size_t>(clampedColumn)];
    }

    // Matches evaluateHeightfieldCornerNormal central/one-sided slope formula identically.
    [[nodiscard]] glm::vec2 evaluateCornerSlope(glm::ivec2 corner) const noexcept {
        constexpr int maximumIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
        const int clampedColumn = std::clamp(corner.x, 0, maximumIndex);
        const int clampedRow = std::clamp(corner.y, 0, maximumIndex);
        const int leftColumn = std::max(clampedColumn - 1, 0);
        const int rightColumn = std::min(clampedColumn + 1, maximumIndex);
        const int northRow = std::max(clampedRow - 1, 0);
        const int southRow = std::min(clampedRow + 1, maximumIndex);
        const float safeSpacing = std::max(spacingMeters, 1.0e-5f);
        const float slopeEast = (readCornerElevationMeters({rightColumn, clampedRow}) -
                                 readCornerElevationMeters({leftColumn, clampedRow})) /
                                (static_cast<float>(rightColumn - leftColumn) * safeSpacing);
        const float slopeSouth = (readCornerElevationMeters({clampedColumn, southRow}) -
                                  readCornerElevationMeters({clampedColumn, northRow})) /
                                 (static_cast<float>(southRow - northRow) * safeSpacing);
        return {slopeEast, slopeSouth};
    }

    [[nodiscard]] glm::vec4 buildWallGeomorphWord(glm::ivec2 startCorner, glm::ivec2 endCorner) const noexcept {
        const glm::vec2 averageSlope = 0.5f * (evaluateCornerSlope(startCorner) + evaluateCornerSlope(endCorner));
        return {
            readCornerElevationMeters(startCorner),
            readCornerElevationMeters(endCorner),
            averageSlope.x,
            averageSlope.y,
        };
    }

    [[nodiscard]] bool isWallEdgeLinearWithinTolerance(glm::ivec2 lineOrigin, glm::ivec2 lineTangent, int startSlot,
                                                       int endSlot, float toleranceMeters = 0.002f) const noexcept {
        if (endSlot - startSlot <= 1) {
            return true;
        }
        const float startElevation = readCornerElevationMeters(lineOrigin + startSlot * lineTangent);
        const float endElevation = readCornerElevationMeters(lineOrigin + endSlot * lineTangent);
        const float inverseSpan = 1.0f / static_cast<float>(endSlot - startSlot);
        for (int slot = startSlot + 1; slot < endSlot; ++slot) {
            const float fraction = static_cast<float>(slot - startSlot) * inverseSpan;
            const float interpolated = startElevation + fraction * (endElevation - startElevation);
            const float actual = readCornerElevationMeters(lineOrigin + slot * lineTangent);
            if (std::abs(actual - interpolated) > toleranceMeters) {
                return false;
            }
        }
        return true;
    }
};

[[nodiscard]] inline SurfaceChunkContinuousGrid synthesizeContinuousCornerGridFromCells(const SampledChunkCells& cells,
                                                                                        float spacingMeters) noexcept {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    SurfaceChunkContinuousGrid grid{};
    grid.spacingMeters = spacingMeters;
    for (int row = 0; row <= cellsPerSide; ++row) {
        for (int column = 0; column <= cellsPerSide; ++column) {
            double elevationSum = 0.0;
            int sampleCount = 0;
            for (int rowOffset = -1; rowOffset <= 0; ++rowOffset) {
                const int cellRow = row + rowOffset;
                if (cellRow < 0 || cellRow >= cellsPerSide) {
                    continue;
                }
                for (int columnOffset = -1; columnOffset <= 0; ++columnOffset) {
                    const int cellColumn = column + columnOffset;
                    if (cellColumn < 0 || cellColumn >= cellsPerSide) {
                        continue;
                    }
                    const std::size_t cellIndex =
                        static_cast<std::size_t>(cellRow) * engine::surfaceExplorer::cellsPerSurfaceChunkSide +
                        static_cast<std::size_t>(cellColumn);
                    elevationSum += engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(cells[cellIndex].column);
                    ++sampleCount;
                }
            }
            const std::size_t cornerIndex =
                static_cast<std::size_t>(row) * heightfieldVerticesPerSide + static_cast<std::size_t>(column);
            grid.cornerElevationsMeters[cornerIndex] =
                sampleCount > 0 ? static_cast<float>(elevationSum / static_cast<double>(sampleCount)) : 0.0f;
        }
    }
    return grid;
}

} // namespace derivean::render::world

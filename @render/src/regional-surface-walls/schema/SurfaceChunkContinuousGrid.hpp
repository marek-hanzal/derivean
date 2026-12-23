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

// Continuous padded corner elevation grid (19x19 = 17x17 chunk corners plus 1-cell ghost border for symmetric
// central-difference normals) shared between fine voxel roof geomorphing, riser wall geomorphing, and adjacent
// continuous heightfield chunks.
struct SurfaceChunkContinuousGrid {
    std::array<float, heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U>
        cornerElevationsMeters{};
    float spacingMeters = 0.25f;

    [[nodiscard]] static constexpr std::size_t paddedCornerIndex(int column, int row) noexcept {
        constexpr int minimumCorner = -1;
        constexpr int maximumCorner = static_cast<int>(heightfieldVerticesPerSide);
        const int clampedColumn = std::clamp(column, minimumCorner, maximumCorner);
        const int clampedRow = std::clamp(row, minimumCorner, maximumCorner);
        return static_cast<std::size_t>(clampedRow + 1) * heightfieldPaddedVerticesPerSide +
               static_cast<std::size_t>(clampedColumn + 1);
    }

    [[nodiscard]] float readCornerElevationMeters(glm::ivec2 corner) const noexcept {
        return cornerElevationsMeters[paddedCornerIndex(corner.x, corner.y)];
    }

    void writeCornerElevationMeters(glm::ivec2 corner, float elevationMeters) noexcept {
        cornerElevationsMeters[paddedCornerIndex(corner.x, corner.y)] = elevationMeters;
    }

    // Matches evaluateHeightfieldBlendedCornerNormal and evaluateMixedCornerNormal symmetric central difference.
    [[nodiscard]] glm::vec2 evaluateCornerSlope(glm::ivec2 corner) const noexcept {
        constexpr int maximumInteriorIndex = static_cast<int>(heightfieldVerticesPerSide - 1U);
        const int clampedColumn = std::clamp(corner.x, 0, maximumInteriorIndex);
        const int clampedRow = std::clamp(corner.y, 0, maximumInteriorIndex);
        const float inverseTwoSpacing = 1.0f / (2.0f * std::max(spacingMeters, 1.0e-5f));
        const float slopeEast = (readCornerElevationMeters({clampedColumn + 1, clampedRow}) -
                                 readCornerElevationMeters({clampedColumn - 1, clampedRow})) *
                                inverseTwoSpacing;
        const float slopeSouth = (readCornerElevationMeters({clampedColumn, clampedRow + 1}) -
                                  readCornerElevationMeters({clampedColumn, clampedRow - 1})) *
                                 inverseTwoSpacing;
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
            grid.writeCornerElevationMeters(
                {column, row},
                sampleCount > 0 ? static_cast<float>(elevationSum / static_cast<double>(sampleCount)) : 0.0f);
        }
    }
    for (int row = -1; row <= cellsPerSide + 1; ++row) {
        const int clampedRow = std::clamp(row, 0, cellsPerSide);
        for (int column = -1; column <= cellsPerSide + 1; ++column) {
            if (row >= 0 && row <= cellsPerSide && column >= 0 && column <= cellsPerSide) {
                continue;
            }
            const int clampedColumn = std::clamp(column, 0, cellsPerSide);
            grid.writeCornerElevationMeters({column, row}, grid.readCornerElevationMeters({clampedColumn, clampedRow}));
        }
    }
    return grid;
}

} // namespace derivean::render::world

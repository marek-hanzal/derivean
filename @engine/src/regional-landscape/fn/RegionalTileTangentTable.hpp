#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::regionalLandscape::detail {

struct RegionalTileTangentTable {
    RegionalCubeFaceBasis faceBasis{};
    std::array<double, regionalTileGridSide + 1U> tangentU{};
    std::array<double, regionalTileGridSide + 1U> tangentV{};

    [[nodiscard]] glm::dvec3 unitDirectionAt(std::uint32_t columnIndex, std::uint32_t rowIndex) const noexcept {
        return glm::normalize(faceBasis.normalAxis + tangentU[columnIndex] * faceBasis.axisU +
                              tangentV[rowIndex] * faceBasis.axisV);
    }
};

[[nodiscard]] inline RegionalTileTangentTable buildRegionalTileTangentTable(const RegionalLandscapeTileKey& tileKey,
                                                                            std::uint32_t tilesPerCubeFace) noexcept {
    RegionalTileTangentTable table{};
    table.faceBasis = computeRegionalCubeFaceBasis(tileKey.cubeFaceIndex);
    const double inverseCoreCells = 1.0 / static_cast<double>(regionalTileCoreCells);
    const double inverseTilesPerFace = 1.0 / static_cast<double>(std::max(tilesPerCubeFace, 1U));
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    for (std::uint32_t index = 0U; index <= regionalTileGridSide; ++index) {
        const double offsetCells = static_cast<double>(index) - static_cast<double>(regionalTileApronCells);
        const double continuousU = static_cast<double>(tileKey.tileColumn) + offsetCells * inverseCoreCells;
        const double continuousV = static_cast<double>(tileKey.tileRow) + offsetCells * inverseCoreCells;
        const double faceU = -1.0 + 2.0 * continuousU * inverseTilesPerFace;
        const double faceV = -1.0 + 2.0 * continuousV * inverseTilesPerFace;
        table.tangentU[index] = std::tan(faceU * quarterPi);
        table.tangentV[index] = std::tan(faceV * quarterPi);
    }
    return table;
}

} // namespace derivean::engine::regionalLandscape::detail

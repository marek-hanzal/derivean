#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Filters a set of VoronoiBrittleFieldSamples down to ONLY those whose unitDirection lies within maximumChordMeters of
// centerDirection. Eliminates O(N_all) Shepard scans on hot early planets while producing bitwise-identical
// evaluations.
inline void filterVoronoiBrittleSamplesByChord(std::span<const VoronoiBrittleFieldSample> allSamples,
                                               const core::Vector3Double& centerDirection, double planetRadiusMeters,
                                               double maximumChordMeters,
                                               std::vector<VoronoiBrittleFieldSample>& filteredOut) {
    filteredOut.clear();
    const double maximumChordSquared = maximumChordMeters * maximumChordMeters;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    for (const auto& sample : allSamples) {
        const core::Vector3Double delta = core::subtractVectors(sample.unitDirection, centerDirection);
        const double chordSquared = radiusSquared * core::computeDotProduct(delta, delta);
        if (chordSquared <= maximumChordSquared) {
            filteredOut.push_back(sample);
        }
    }
}

// Computes exact bounding center direction and conservative chord radius covering all 304 x 304 cells of a tile.
inline void computeTileBoundingChord(std::span<const core::Vector3Double> cellUnitDirections, double planetRadiusMeters,
                                     core::Vector3Double& centerDirectionOut, double& boundingChordMetersOut) noexcept {
    if (cellUnitDirections.empty()) {
        centerDirectionOut = {1.0, 0.0, 0.0};
        boundingChordMetersOut = 0.0;
        return;
    }
    const std::size_t side =
        static_cast<std::size_t>(std::llround(std::sqrt(static_cast<double>(cellUnitDirections.size()))));
    const std::size_t centerIndex = (side / 2U) * side + (side / 2U);
    centerDirectionOut = cellUnitDirections[std::min(centerIndex, cellUnitDirections.size() - 1U)];
    const std::array<std::size_t, 4U> cornerIndices{
        0U,
        side > 0U ? (side - 1U) : 0U,
        side > 0U ? ((side - 1U) * side) : 0U,
        cellUnitDirections.size() - 1U,
    };
    double maximumChordSquared = 0.0;
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    for (const std::size_t cornerIndex : cornerIndices) {
        const core::Vector3Double delta = core::subtractVectors(cellUnitDirections[cornerIndex], centerDirectionOut);
        maximumChordSquared = std::max(maximumChordSquared, radiusSquared * core::computeDotProduct(delta, delta));
    }
    boundingChordMetersOut = 1.08 * std::sqrt(maximumChordSquared);
}

// World-grid-aligned coarse sampling layout for smooth L_surface (~50 km) Voronoi Shepard fields on a 304 x 304 tile.
// Because halo=24 and core=256 are congruent modulo stride (for stride dividing 256, e.g. 4, 8, or 16), adjacent tiles
// sample bitwise-identical world-fixed lattice nodes -> exact < 1 mm / < 0.01 K tile seam continuity.
struct AlignedTileCoarseLatticeLayout {
    std::vector<std::uint32_t> nodeIndices;
    std::array<std::uint32_t, regionalTileTotalSideCells> bracketIndex{};
    std::array<float, regionalTileTotalSideCells> bracketFraction{};
};

[[nodiscard]] inline AlignedTileCoarseLatticeLayout buildAlignedTileCoarseLatticeLayout(std::uint32_t stride) {
    AlignedTileCoarseLatticeLayout layout{};
    const std::uint32_t safeStride = std::max(stride, 1U);
    const std::uint32_t phaseOffset = regionalTileHaloCells % safeStride;
    layout.nodeIndices.push_back(0U);
    std::uint32_t cursor = phaseOffset;
    if (cursor == 0U) {
        cursor = safeStride;
    }
    while (cursor < regionalTileTotalSideCells - 1U) {
        layout.nodeIndices.push_back(cursor);
        cursor += safeStride;
    }
    layout.nodeIndices.push_back(regionalTileTotalSideCells - 1U);

    const std::size_t nodeCount = layout.nodeIndices.size();
    std::uint32_t currentBracket = 0U;
    for (std::uint32_t cell = 0U; cell < regionalTileTotalSideCells; ++cell) {
        while (currentBracket + 2U < nodeCount && cell >= layout.nodeIndices[currentBracket + 1U]) {
            ++currentBracket;
        }
        layout.bracketIndex[cell] = currentBracket;
        const float span =
            static_cast<float>(layout.nodeIndices[currentBracket + 1U] - layout.nodeIndices[currentBracket]);
        layout.bracketFraction[cell] =
            span > 0.0f ? std::clamp(static_cast<float>(cell - layout.nodeIndices[currentBracket]) / span, 0.0f, 1.0f)
                        : 0.0f;
    }
    return layout;
}

} // namespace derivean::engine::regionalCrustCascade

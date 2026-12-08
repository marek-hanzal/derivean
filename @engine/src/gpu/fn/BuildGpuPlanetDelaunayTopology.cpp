#include "gpu/fn/BuildGpuPlanetDelaunayTopology.hpp"

#include "gpu/fn/SplitGpuDoubleSingle.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <limits>

namespace derivean::engine::gpu {

std::vector<GpuPlanetDelaunayTriangleTopology> buildGpuPlanetDelaunayTopology(
    const simulation::sphere::VoronoiSphereGrid& grid
) {
    using namespace simulation::math;
    if (grid.triangles.size() > std::numeric_limits<std::uint32_t>::max() / sizeof(GpuPlanetDelaunayTriangleTopology)) {
        return {};
    }
    std::vector<GpuPlanetDelaunayTriangleTopology> packedTriangles;
    packedTriangles.reserve(grid.triangles.size());
    for (const auto& triangle : grid.triangles) {
        const auto [firstIndex, secondIndex, thirdIndex] = triangle.vertexIndices;
        if (firstIndex >= grid.cellDirections.size() || secondIndex >= grid.cellDirections.size() ||
            thirdIndex >= grid.cellDirections.size()) {
            return {};
        }
        const auto& first = grid.cellDirections[firstIndex];
        const auto& second = grid.cellDirections[secondIndex];
        const auto& third = grid.cellDirections[thirdIndex];
        const auto firstChord = subtractVectors(second, first);
        const auto secondChord = subtractVectors(third, first);
        // Rows of the inverse vertex matrix. Using local chords avoids cancellation in
        // the determinant and aligns the basis with the locator's signed-volume weights.
        const double determinant = computeDotProduct(first, computeCrossProduct(firstChord, secondChord));
        if (!(determinant > 0.0) || !std::isfinite(determinant)) {
            return {};
        }
        const std::array cofactorRows{
            computeCrossProduct(second, subtractVectors(third, second)),
            computeCrossProduct(first, scaleVector(secondChord, -1.0)),
            computeCrossProduct(first, firstChord),
        };
        GpuPlanetDelaunayTriangleTopology packed{};
        packed.cellIndices = {firstIndex, secondIndex, thirdIndex, 0};
        for (std::size_t row = 0; row < cofactorRows.size(); ++row) {
            const auto& basis = cofactorRows[row];
            const std::array coordinates{basis.coordinateX, basis.coordinateY, basis.coordinateZ};
            for (std::size_t component = 0; component < coordinates.size(); ++component) {
                const double coefficient = coordinates[component] / determinant;
                if (!std::isfinite(coefficient) || std::abs(coefficient) > std::numeric_limits<float>::max()) {
                    return {};
                }
                const auto words = splitGpuDoubleSingle(coefficient);
                packed.dualBasisHigh[row][component] = words[0];
                packed.dualBasisLow[row][component] = words[1];
            }
        }
        packedTriangles.push_back(packed);
    }
    return packedTriangles;
}

} // namespace derivean::engine::gpu

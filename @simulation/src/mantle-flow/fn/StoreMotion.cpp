#include "mantle-flow/fn/Flow.hpp"

#include "interior/fn/ShellGeometry.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mantle {

// Reconstruct the two tangential components by weighted least squares.
// The signed face streams remain authoritative for the next projection.
bool storeMotion(const FlowState& state, magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid) {
    const auto depths = ocean.layers.size();
    const auto& matrix = state.levels.front();
    for (std::size_t depth = 0; depth < depths; ++depth) {
        auto& layer = ocean.layers[depth];
        const auto& shell = layer.shell;
        const double density = shell.referenceDensityKilogramsPerCubicMeter;
        for (std::size_t edge = 0; edge < grid.edges.size(); ++edge) {
            layer.lateralKilogramsPerSecond[edge] = state.lateral[edge * depths + depth];
        }
        for (std::size_t column = 0; column < grid.totalCellCount; ++column) {
            const auto row = column * depths + depth;
            auto& cell = layer.cells[column];
            cell.dynamicPressurePascals = state.pressure[row] * density;
            cell.innerFaceOutwardKilogramsPerSecond = state.outward[row];
            if (grid.edges.empty()) {
                continue;
            }
            const auto& east = grid.cellEastTangents[column];
            const auto& north = grid.cellNorthTangents[column];
            double eastEast = 0, eastNorth = 0, northNorth = 0, eastLoad = 0, northLoad = 0;
            for (auto cursor = matrix.firstSide[column]; cursor < matrix.firstSide[column + 1]; ++cursor) {
                const auto side = matrix.sides[cursor];
                const auto& edge = grid.edges[side / 2];
                const auto& tangent = side % 2 == 0 ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const double outward = (side % 2 == 0 ? 1.0 : -1.0) * layer.lateralKilogramsPerSecond[side / 2];
                const double densityArea = density * interior::lateralFaceAreaSquareMeters(shell, grid, side / 2);
                const double alongEast = math::computeDotProduct(tangent, east);
                const double alongNorth = math::computeDotProduct(tangent, north);
                eastEast += densityArea * alongEast * alongEast;
                eastNorth += densityArea * alongEast * alongNorth;
                northNorth += densityArea * alongNorth * alongNorth;
                eastLoad += outward * alongEast;
                northLoad += outward * alongNorth;
            }
            const double determinant = eastEast * northNorth - eastNorth * eastNorth;
            if (!(determinant > 0)) {
                return false;
            }
            const double eastSpeed = (northNorth * eastLoad - eastNorth * northLoad) / determinant;
            const double northSpeed = (eastEast * northLoad - eastNorth * eastLoad) / determinant;
            const auto radial = [&](std::size_t face, double radius) {
                return state.outward[face] / (state.interfaces[face % depths].densityKilogramsPerCubicMeter *
                                              interior::radialFaceAreaSquareMeters(grid, column, radius));
            };
            const double above = depth > 0 ? radial(row - 1, shell.outerRadiusMeters) : 0.0;
            const double below = depth + 1 < depths ? radial(row, shell.innerRadiusMeters) : 0.0;
            const double weight = (shell.sampleRadiusMeters - shell.innerRadiusMeters) /
                                  (shell.outerRadiusMeters - shell.innerRadiusMeters);
            const auto tangent =
                math::addVectors(math::scaleVector(east, eastSpeed), math::scaleVector(north, northSpeed));
            const auto velocity = math::addVectors(
                tangent, math::scaleVector(grid.cellDirections[column], std::lerp(below, above, weight)));
            if (!std::isfinite(math::computeVectorLengthSquared(velocity) + std::abs(cell.dynamicPressurePascals))) {
                return false;
            }
            layer.portions[column].momentumKilogramMetersPerSecond = math::scaleVector(velocity, state.mass[row]);
            ocean.cells[column].peakSpeedMetersPerSecond =
                std::max(ocean.cells[column].peakSpeedMetersPerSecond, math::computeVectorLength(velocity));
        }
    }
    return true;
}

} // namespace derivean::simulation::mantle

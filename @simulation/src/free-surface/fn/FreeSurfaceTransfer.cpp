#include "free-surface/fn/FreeSurface.hpp"

#include <vector>

namespace derivean::simulation::planet {

bool freeSurfaceTransfer(const world::WorldGrid& grid, std::span<const MantleEdge> edges,
                         std::span<const MantleResponse> responses, std::span<const double> heightMeters,
                         double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared, double seconds,
                         std::span<double> signedMassKilograms) {
    if (grid.totalCellCount > world::planetSurfaceCellCount || edges.size() != 2 * grid.totalCellCount) {
        return false;
    }
    std::vector<SurfaceExchange> columns(grid.totalCellCount);
    std::vector<double> mobility(edges.size());
    return requestSurfaceTransfer(grid, edges, responses, heightMeters, densityKilogramsPerCubicMeter,
                                  gravityMetersPerSecondSquared, seconds, signedMassKilograms, mobility, columns) &&
           limitSurfaceTransfer(grid, edges, heightMeters, densityKilogramsPerCubicMeter, columns, signedMassKilograms);
}

} // namespace derivean::simulation::planet

#include "silicate-motion/fn/FlowGrid.hpp"
#include "silicate-motion/fn/SurfaceMotion.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include <cmath>
#include <numbers>

namespace derivean::simulation::motion {

std::vector<FlowSide> panelSides(const world::WorldGrid& grid, const magma::MantleLayer& surface) {
    std::vector<FlowSide> sides;
    sides.reserve(2 * grid.totalCellCount);
    const auto& shell = surface.shell;
    const double span =
        (shell.outerRadiusMeters - shell.innerRadiusMeters) * (shell.outerRadiusMeters + shell.innerRadiusMeters);
    // Each shared side is planar through the centre. Its area scales exactly with the difference of squared radii.
    for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
        const auto address = world::columnAddress(grid, surface.radialIndex, index);
        for (const auto& part : world::faceParts(grid, {}, address)) {
            if (part.side >= 4) {
                continue;
            }
            if (!part.neighbor || !(part.areaSquareMeters > 0.)) {
                return {};
            }
            const auto& next = *part.neighbor;
            const auto other = world::surfaceIndex(grid.panelWidth, next.block, next.root[0], next.root[1]);
            if (other <= index) {
                continue;
            }
            const auto normal = world::normalizeVector(part.outwardAreaVectorSquareMeters);
            const auto separation = world::subtractVectors(grid.cellDirections[other], grid.cellDirections[index]);
            const double distance = world::computeDotProduct(normal, separation);
            if (!(distance > 0.)) {
                return {};
            }
            sides.push_back({index, other, normal, part.areaSquareMeters / span, distance});
        }
    }
    return sides;
}

// Sum the spectral radii in all directions. The inradius of the thinnest
// surface column alone would miss the horizontal restriction in deeper shells.
double stableSeconds(const planet::PlanetMaterials& materials) {
    const auto& grid = *materials.inventory->grid;
    double rate = 0.;
    const double radius = grid.planetRadiusMeters;
    for (const auto& layer : materials.magmaOcean.layers) {
        const auto& shell = layer.shell;
        const double inner = shell.innerRadiusMeters;
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            const auto& cell = layer.cells[index];
            const double outer =
                shell.outerRadiusMeters +
                (&layer == &materials.magmaOcean.layers.front() ? surfaceHeight(*materials.inventory, index) : 0.);
            const double thickness = outer - inner;
            const double angle = grid.cellAreasSquareMeters[index] / (radius * radius);
            const double volume = angle * thickness * (outer * outer + outer * inner + inner * inner) / 3.;
            const double area = angle * (outer * outer + inner * inner) +
                                4. * (std::numbers::pi / 2.) / grid.panelWidth * thickness * (outer + inner) / 2.;
            const double speed = cell.soundSpeedMetersPerSecond + cell.speedMetersPerSecond;
            rate = std::max(rate, speed * area / volume);
        }
    }
    return 1. / rate;
}
} // namespace derivean::simulation::motion

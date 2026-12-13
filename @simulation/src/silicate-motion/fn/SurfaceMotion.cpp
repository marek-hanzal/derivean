#include "silicate-motion/fn/SurfaceMotion.hpp"

namespace derivean::simulation::motion {
namespace {

// Linear continuation of the reference hydrostatic pressure to the moved face.
double pressureDeviation(const planet::PlanetMaterials& materials, std::size_t index, double height) {
    const auto& shell = materials.magmaOcean.layers.front().shell;
    return materials.atmosphere.columns[index].surfacePressurePascals - shell.outerPressurePascals +
           height * shell.referenceDensityKilogramsPerCubicMeter * shell.gravityMetersPerSecondSquared;
}
} // namespace

bool surfaceSide(const planet::PlanetMaterials& materials, Transport& transport, const FlowSide& side, double seconds) {
    const auto& shell = materials.magmaOcean.layers.front().shell;
    const auto first = surfaceHeight(*materials.inventory, side.left);
    const auto second = surfaceHeight(*materials.inventory, side.right);
    const double height = std::min(first, second);
    const double outer = shell.outerRadiusMeters + height;
    const double inner = shell.innerRadiusMeters;
    const double scale = seconds * side.areaPerSquaredRadiusDifference;
    // The overlap exchanges matter. The remaining strip sees the adjacent gas load.
    if (first != second) {
        const auto higher = first > second ? side.left : side.right;
        const auto lower = first > second ? side.right : side.left;
        const double exposed = scale * (first - second) * (2. * shell.outerRadiusMeters + first + second);
        const double pressure = pressureDeviation(materials, lower, .5 * (first + second));
        const auto reaction = fluxPacket(0., 0., world::scaleVector(side.normal, exposed * pressure));
        if (!reaction || !postChange(transport.cells[higher].change, *reaction, true)) {
            return false;
        }
    }
    const double drop = shell.gravityMetersPerSecondSquared * (sampleRise(shell, first) - sampleRise(shell, second));
    const double middle = interior::radialCentroidMeters(outer, inner);
    const double reference = shell.samplePressurePascals - shell.referenceDensityKilogramsPerCubicMeter *
                                                               shell.gravityMetersPerSecondSquared *
                                                               (middle - shell.sampleRadiusMeters);
    return transportAcross(transport, transport.cells[side.left], transport.cells[side.right], side.normal,
                           scale * (outer - inner) * (outer + inner), middle * side.angularDistance, reference, drop);
}

bool moveSurface(planet::PlanetMaterials& materials, world::MaterialInventory& inventory, FlowCell& cell,
                 std::size_t index, double seconds) {
    const auto& grid = *inventory.grid;
    const auto& shell = materials.magmaOcean.layers.front().shell;
    const double height = surfaceHeight(inventory, index);
    const double pressure = pressureDeviation(materials, index, height);
    const auto normal = world::normalizeVector(grid.cellNormalIntegrals[index]);
    // Match the outgoing silicate characteristic against a prescribed gas pressure.
    // The surface follows the fluid. There is pressure work but zero mass crossing.
    const double speed =
        world::computeDotProduct(normal, cell.velocity) + (cell.pressureDeviation - pressure) / cell.impedance;
    const double next = height + seconds * speed;
    const double radius = grid.planetRadiusMeters;
    const double inner = shell.innerRadiusMeters;
    if (!(next > inner - radius && next < grid.sphericalRadiiMeters[materials.magmaOcean.layers.size() + 1] - radius)) {
        return false;
    }
    const double angle = grid.cellAreasSquareMeters[index] / (radius * radius);
    const double swept = world::integratedVolumeCubicMeters(angle, radius + height, radius + next, next - height);
    const auto areaSeconds =
        world::scaleVector(grid.cellNormalIntegrals[index], seconds * (radius + height) * (radius + height));
    const auto force = fluxPacket(0., 0., world::scaleVector(areaSeconds, pressure));
    if (!force || !postChange(cell.change, *force, true)) {
        return false;
    }
    const double work = -materials.atmosphere.columns[index].surfacePressurePascals * swept;
    const double rise = sampleRise(shell, next) - sampleRise(shell, height);
    cell.mechanicalWork +=
        work - (cell.mass + world::massKilograms(cell.change)) * shell.gravityMetersPerSecondSquared * rise;
    materials.magmaOcean.gasBoundaryWorkJoules += work;
    inventory.surfaceDisplacementsMeters[index] = next;
    return true;
}
} // namespace derivean::simulation::motion

#include "silicate-motion/fn/SurfaceMotion.hpp"
#include <numeric>

namespace derivean::simulation::motion {

// Walk the union of both sets of heights, starting at their shared fixed base.
// A horizontal wall has no normal mesh velocity. Each strip has exactly one
// pressure load and either an opposite packet or a prescribed exterior state.
bool surfaceSide(const planet::PlanetMaterials& materials, Transport& transport, const FlowSide& side,
                 std::span<const ReferenceLayer> moving, double seconds) {
    const auto count = materials.inventory->grid->totalCellCount;
    auto first = moving.size(), second = first;
    double inner = moving.back().shell->innerRadiusMeters;
    while (first || second) {
        auto* left = first ? &transport.cells[(first - 1) * count + side.left] : nullptr;
        auto* right = second ? &transport.cells[(second - 1) * count + side.right] : nullptr;
        if (first == second) {
            const auto& shell = *moving[first - 1].shell;
            if (inner == shell.innerRadiusMeters && left->innerRadius == inner && right->innerRadius == inner &&
                left->outerRadius == shell.outerRadiusMeters && right->outerRadius == shell.outerRadiusMeters) {
                if (!alignedSide(transport, side, *left, *right, shell, seconds)) {
                    return false;
                }
                --first;
                --second;
                inner = shell.outerRadiusMeters;
                continue;
            }
        }
        const double outer =
            left && right ? std::min(left->outerRadius, right->outerRadius) : (left ? left : right)->outerRadius;
        if (!(outer > inner)) {
            return false;
        }
        const double areaSeconds = seconds * side.areaPerSquaredRadiusDifference * (outer - inner) * (outer + inner);
        const double middle = std::midpoint(inner, outer);
        const double reference = pressureAndPotential(moving, std::max(first, second) - 1, middle).first;
        if (left && right) {
            const auto fullSide = [&](const FlowCell& cell) {
                return seconds * side.areaPerSquaredRadiusDifference * (cell.outerRadius - cell.innerRadius) *
                       (cell.outerRadius + cell.innerRadius);
            };
            if (!transportAcross(transport, *left, *right, side.normal, areaSeconds, middle * side.angularDistance,
                                 reference, left->potential - right->potential, 0., fullSide(*left), fullSide(*right),
                                 side.leftSide, side.rightSide)) {
                return false;
            }
        } else {
            const auto lower = left ? side.right : side.left;
            const double deviation = materials.atmosphere.columns[lower].surfacePressurePascals - reference;
            const auto impulse = fluxPacket(0., 0., world::scaleVector(side.normal, areaSeconds * deviation));
            if (!impulse || !postChange((left ? left : right)->change, *impulse, left != nullptr)) {
                return false;
            }
        }
        if (left && outer == left->outerRadius) {
            --first;
        }
        if (right && outer == right->outerRadius) {
            --second;
        }
        inner = outer;
    }
    return true;
}

bool moveSurface(planet::PlanetMaterials& materials, world::MaterialInventory& inventory, FlowCell& cell,
                 std::span<const ReferenceLayer> profile, std::size_t index, double seconds) {
    const auto& grid = *inventory.grid;
    const double height = world::surfaceDisplacementMeters(inventory, index);
    const double load = materials.atmosphere.columns[index].surfacePressurePascals;
    const double pressure = load - pressureAndPotential(profile, 0, cell.outerRadius).first;
    const auto normal = world::normalizeVector(grid.cellNormalIntegrals[index]);
    // Match the outgoing silicate characteristic against a prescribed gas pressure.
    const double speed =
        world::computeDotProduct(normal, cell.velocity) + (cell.pressureDeviation - pressure) / cell.impedance;
    const double next = height + seconds * speed;
    const double radius = grid.planetRadiusMeters;
    const double angle = grid.cellAreasSquareMeters[index] / (radius * radius);
    const double swept = world::integratedVolumeCubicMeters(angle, radius + height, radius + next, next - height);
    const auto areaSeconds =
        world::scaleVector(grid.cellNormalIntegrals[index], seconds * cell.outerRadius * cell.outerRadius);
    const auto force = fluxPacket(0., 0., world::scaleVector(areaSeconds, pressure));
    if (!force || !postChange(cell.change, *force, true)) {
        return false;
    }
    const double work = -load * swept;
    cell.mechanicalWork += work;
    materials.magmaOcean.gasBoundaryWorkJoules += work;
    inventory.surfaceDisplacementsMeters[index] = next;
    return true;
}
} // namespace derivean::simulation::motion

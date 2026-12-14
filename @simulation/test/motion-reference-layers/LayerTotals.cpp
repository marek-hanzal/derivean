#include "LayerChecks.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include <cstdint>

namespace derivean::simulation::test::motionReference::layers {
LayerPair measureLayers(const world::MaterialFields& fields) {
    LayerPair totals{};
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        auto& layer = totals[layerOf(owner)];
        const auto components = world::pointComponents(fields, owner);
        require(components.size() == 2 && components.front().component == 0 && components.back().component == 1,
                "S01 layer component identity changed");
        layer.kilograms[0] += components.front().kilograms;
        layer.kilograms[1] += components.back().kilograms;
        const double mass = components.front().kilograms + components.back().kilograms;
        const auto& extent = fields.extents[owner];
        const double volume = world::materialVolumeCubicMeters(extent);
        const auto center = world::subtractVectors(world::volumeCentroid(extent), centerMeters);
        layer.firstMomentKilogramMeters =
            world::addVectors(layer.firstMomentKilogramMeters, world::scaleVector(center, mass));
        layer.volumeCubicMeters += volume;
        layer.internalJoules += fields.internalEnergyJoules.at(owner);
        const auto momentum = fields.momentumKilogramMetersPerSecond.at(owner);
        layer.momentumKilogramMetersPerSecond = world::addVectors(layer.momentumKilogramMetersPerSecond, momentum);

        // Powell & Abel (2015), Eq. 3.3. The four diagonal products have twice the off-diagonal weight.
        Vector3Double velocitySum{};
        Vector3Double diagonalMoment{};
        double diagonalSpeedSquared = 0;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto position = extent.cornersMeters[corner];
            const auto trace = checked(world::sampleMaterialField(fields, owner, position), "read stored corner");
            require(trace.velocityMetersPerSecond.has_value(), "occupied layer has no corner velocity");
            compare(trace.densityKilogramsPerCubicMeter, mass / volume, rounding * mass / volume,
                    "uniform density (kg/m^3)");
            const auto velocity = *trace.velocityMetersPerSecond;
            velocitySum = world::addVectors(velocitySum, velocity);
            diagonalSpeedSquared += world::computeVectorLengthSquared(velocity);
            const auto arm = world::subtractVectors(position, centerMeters);
            diagonalMoment = world::addVectors(diagonalMoment, world::computeCrossProduct(arm, velocity));
        }
        compare(world::scaleVector(velocitySum, mass / 4), momentum, rounding * mass * 8,
                "integrated owner momentum (kg m/s)");
        const auto outerMoment = world::computeCrossProduct(world::scaleVector(center, 4), velocitySum);
        layer.angularMomentumKilogramMetersSquaredPerSecond =
            world::addVectors(layer.angularMomentumKilogramMetersSquaredPerSecond,
                              world::scaleVector(world::addVectors(outerMoment, diagonalMoment), mass / 20));
        layer.kineticJoules += mass / 40 * (world::computeVectorLengthSquared(velocitySum) + diagonalSpeedSquared);
    }
    return totals;
}
} // namespace derivean::simulation::test::motionReference::layers

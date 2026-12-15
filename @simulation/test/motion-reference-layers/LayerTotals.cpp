#include "LayerChecks.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <algorithm>
#include <cstdint>

namespace derivean::simulation::test::motionReference::layers {
namespace {
void includeOwner(LayerTotals& layer, const world::MaterialFields& fields, std::uint32_t owner, double mass) {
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
        layer.maximumSpeedMetersPerSecond =
            std::max(layer.maximumSpeedMetersPerSecond, world::computeVectorLength(velocity));
        velocitySum = world::addVectors(velocitySum, velocity);
        diagonalSpeedSquared += world::computeVectorLengthSquared(velocity);
        const auto arm = world::subtractVectors(position, centerMeters);
        diagonalMoment = world::addVectors(diagonalMoment, world::computeCrossProduct(arm, velocity));
    }
    compare(world::scaleVector(velocitySum, mass / 4), momentum,
            rounding * mass * std::max(8., layer.maximumSpeedMetersPerSecond), "integrated owner momentum (kg m/s)");
    const auto outerMoment = world::computeCrossProduct(world::scaleVector(center, 4), velocitySum);
    layer.angularMomentumKilogramMetersSquaredPerSecond =
        world::addVectors(layer.angularMomentumKilogramMetersSquaredPerSecond,
                          world::scaleVector(world::addVectors(outerMoment, diagonalMoment), mass / 20));
    layer.kineticJoules += mass / 40 * (world::computeVectorLengthSquared(velocitySum) + diagonalSpeedSquared);
}

LayerTotals inventory(const world::MaterialFields& fields) {
    LayerTotals totals{};
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        includeOwner(totals, fields, owner, world::pointProperties(fields, owner).massKilograms);
    }
    return totals;
}
} // namespace

void checkContactBalance(const world::MatterView& start, const motion::MotionResult& result, double seconds) {
    const auto& initial = *start->fields;
    const auto& fields = *result.matter->fields;
    require(fields.revision == initial.revision + 1 && fields.extents.size() == initial.extents.size() &&
                fields.components == initial.components && fields.componentOffsets == initial.componentOffsets,
            "contact changed an owner or component inventory");
    compare(result.report.elapsedSeconds, seconds, rounding * seconds, "contact duration (s)");
    for (std::size_t first = 0; first < fields.extents.size(); ++first) {
        for (std::size_t second = first + 1; second < fields.extents.size(); ++second) {
            require(!world::interiorsIntersect(fields.extents[first], fields.extents[second]),
                    std::format("interpenetrating owners {} and {} after contact", first, second));
        }
    }
    const auto before = inventory(initial);
    const auto after = inventory(fields);
    double mass = 0;
    for (const auto& component : fields.components) {
        mass += component.kilograms;
    }
    const double momentumScale =
        std::max({8., before.maximumSpeedMetersPerSecond, after.maximumSpeedMetersPerSecond}) * mass;
    for (std::size_t owner = 0; owner < fields.extents.size(); ++owner) {
        const auto& receipt = result.report.work.at(owner);
        const auto change = world::subtractVectors(fields.momentumKilogramMetersPerSecond[owner],
                                                   initial.momentumKilogramMetersPerSecond[owner]);
        compare(world::subtractVectors(change, receipt.gravityImpulseKilogramMetersPerSecond),
                receipt.pressureImpulseKilogramMetersPerSecond, rounding * momentumScale,
                "owner pressure impulse (N s)");
    }
    compare(after.firstMomentKilogramMeters,
            world::addVectors(before.firstMomentKilogramMeters,
                              world::scaleVector(before.momentumKilogramMetersPerSecond, seconds)),
            rounding * mass * 16, "contact mass moment (kg m)");
    compare(after.momentumKilogramMetersPerSecond, before.momentumKilogramMetersPerSecond, rounding * momentumScale,
            "contact momentum (kg m/s)");
    compare(after.angularMomentumKilogramMetersSquaredPerSecond, before.angularMomentumKilogramMetersSquaredPerSecond,
            rounding * momentumScale * 16, "contact angular momentum (kg m^2/s)");
    const auto gravity = checked(motion::evaluateMotionGravity(start->fields), "contact initial gravity");
    const double potential = result.mechanics.potentialEnergyJoules - gravity.mechanics.potentialEnergyJoules;
    const double kinetic = after.kineticJoules - before.kineticJoules;
    const double internal = after.internalJoules - before.internalJoules;
    const double arithmetic = rounding * (before.internalJoules + before.kineticJoules);
    const double exchange = std::max({std::abs(potential), std::abs(kinetic), std::abs(internal)});
    compare(result.report.balance.energyResidualJoules, kinetic + internal + potential, arithmetic,
            "reported contact energy residual (J)");
    compare(kinetic + internal + potential, 0, arithmetic + motion::MotionLimits{}.maximumRelativeError * exchange,
            "contact energy residual (J)");
}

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
        includeOwner(layer, fields, owner, mass);
    }
    return totals;
}
} // namespace derivean::simulation::test::motionReference::layers

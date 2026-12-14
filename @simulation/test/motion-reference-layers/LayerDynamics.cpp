#include "LayerChecks.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/ControlVolumes.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MatterView facingLayers(double gapMeters, double approachMetersPerSecond) {
    auto points = separatedLayers();
    for (std::size_t owner = 0; owner < points.size(); ++owner) {
        auto& point = points[owner];
        const double direction = layerOf(owner) == 0 ? 1 : -1;
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateZ += direction * (0.5 - gapMeters) / 2;
        }
        // Give the upper owners a distinct composition at the same mass.
        if (direction < 0) {
            point.components = {{0, 25}, {1, 100}};
        }
        point.momentumKilogramMetersPerSecond = {0, 0, direction * 125 * approachMetersPerSecond};
        point.internalEnergyJoules /= 1024;
    }
    return checked(world::makeMatterView(points, 474, {unitCube, 1, 100}), "store facing layers");
}

std::optional<motion::MotionContact> firstContact(const world::MatterView& start, double seconds) {
    auto end = start->fields->extents;
    std::vector<std::size_t> components;
    for (std::uint32_t owner = 0; owner < end.size(); ++owner) {
        components.push_back(layerOf(owner));
        const auto velocity = world::pointProperties(*start->fields, owner).velocityMetersPerSecond;
        for (auto& corner : end[owner].cornersMeters) {
            corner = world::addVectors(corner, world::scaleVector(velocity, seconds));
        }
    }
    return checked(motion::firstMotionContact(start, end, components), "sweep facing layers");
}

void checkTriangularContact() {
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
    constexpr world::MaterialVolume upper{{{{0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {0, 0, 2}}}};
    const std::array pair{world::MaterialPointInput{lower, {{0, 1}}, 1, {}},
                          world::MaterialPointInput{upper, {{0, 1}}, 1, {0, 0, -4}}};
    const auto start =
        checked(world::makeMatterView(pair, 474, {{{0, 0, -1}, {1, 1, 2}}, 1, 100}), "store opposing triangles");
    auto end = start->fields->extents;
    for (auto& corner : end[1].cornersMeters) {
        corner.coordinateZ -= 4;
    }
    constexpr std::array<std::size_t, 2> components{0, 1};
    const auto contact = checked(motion::firstMotionContact(start, end, components), "sweep opposing triangles");
    require(contact && contact->firstPoint < 2 && contact->secondPoint < 2 &&
                contact->firstPoint != contact->secondPoint,
            "expected the two triangular faces to meet");
    compare(contact->timeFraction, 0.25, rounding, "triangular contact fraction");
    compare(contact->positionMeters, {1.0 / 3, 1.0 / 3, 0}, rounding, "contact centroid (m)");
    compare(contact->unitNormalFromFirst, {0, 0, contact->firstPoint == 0 ? 1.0 : -1.0}, rounding, "triangle normal");
}

void checkMovingImpact() {
    // At 1 m the gap is one binary64 spacing. Contact at 2^-54 s is independent of common drift.
    constexpr double height = 1.0 + 0x1p-52;
    constexpr double seconds = 1.0 / 8192;
    constexpr world::MaterialVolume lower{{{{0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {0, 0, 0}}}};
    constexpr world::MaterialVolume upper{{{{0, 0, height}, {1, 0, height}, {0, 1, height}, {0, 0, 2}}}};
    const auto impact = [&](double drift) {
        const std::array pair{world::MaterialPointInput{lower, {{0, 1}}, 1, {0, 0, drift + 2}},
                              world::MaterialPointInput{upper, {{0, 1}}, 1, {0, 0, drift - 2}}};
        const auto start =
            checked(world::makeMatterView(pair, 474, {{{0, 0, 0}, {1, 1, 2}}, 1, 100}), "store moving faces");
        auto result = checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas),
                              std::format("advance one-spacing impact with drift {} m/s", drift));
        compare(result.report.elapsedSeconds, seconds, rounding * seconds, "moving impact interval (s)");
        const auto impulse = result.report.work.at(0).pressureImpulseKilogramMetersPerSecond;
        require(impulse.coordinateZ < 0, "missing repulsive contact impulse");
        compare(world::addVectors(impulse, result.report.work.at(1).pressureImpulseKilogramMetersPerSecond), {},
                rounding * 8, "opposing contact impulses (N s)");
        return result.matter->fields;
    };
    const auto reference = impact(0);
    const auto stationary = checked(motion::motionVelocities(*reference), "read reference velocities");
    for (double drift : {-4., 4.}) {
        const auto fields = impact(drift);
        const auto velocities = checked(motion::motionVelocities(*fields), "read moving velocities");
        for (std::size_t owner = 0; owner < 2; ++owner) {
            compare(fields->internalEnergyJoules.at(owner), reference->internalEnergyJoules.at(owner), rounding,
                    "moving impact internal energy (J)");
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto position = reference->extents.at(owner).cornersMeters[corner];
                compare(fields->extents.at(owner).cornersMeters[corner],
                        world::addVectors(position, {0, 0, drift * seconds}), rounding * 2,
                        "moving impact position (m)");
                compare(velocities.at(owner)[corner], world::addVectors(stationary.at(owner)[corner], {0, 0, drift}),
                        rounding * 8, "moving impact velocity (m/s)");
            }
        }
    }
}

void checkSweep(const world::MatterView& closing) {
    require(!firstContact(closing, 0.0625), "premature contact across the vacuum gap");
    // In 3/8 s both layers would fully exchange places. Both endpoints are disjoint.
    const auto contact = firstContact(closing, 0.375);
    require(contact && contact->firstPoint < 12 && contact->secondPoint < 12 &&
                layerOf(contact->firstPoint) != layerOf(contact->secondPoint),
            "missed interior contact of disjoint endpoints");
    compare(contact->timeFraction, 1.0 / 3, rounding, "first contact fraction");
    compare(contact->positionMeters.coordinateZ, 0.5, rounding, "first contact height (m)");
    const double direction = layerOf(contact->firstPoint) == 0 ? 1 : -1;
    compare(contact->unitNormalFromFirst, {0, 0, direction}, rounding, "first contact normal");
    const auto parting = facingLayers(0, -2);
    require(!firstContact(parting, 0.0625), "touching layers cannot separate");
}

void checkFreeSurfaces(const motion::MotionResult& step) {
    const double seconds = step.report.elapsedSeconds;
    const auto distance = clearance(step.matter);
    require(distance.lowerMeters > 0.49 && distance.upperMeters < 0.5, "expected closing free surfaces over a gap");
    const auto& extents = step.matter->fields->extents;
    for (std::size_t owner = 0; owner < extents.size(); ++owner) {
        for (const auto& position : extents[owner].cornersMeters) {
            const auto offset = world::subtractVectors(position, centerMeters);
            const double height = layerOf(owner) == 0 ? -offset.coordinateZ : offset.coordinateZ;
            require(std::abs(offset.coordinateX) < 0.51 && std::abs(offset.coordinateY) < 0.51 && height > 0.245 &&
                        height < 0.51,
                    "free surface outside gravity check bounds");
        }
    }
    const auto inventories = measureLayers(*step.matter->fields);
    for (std::size_t layer = 0; layer < 2; ++layer) {
        Vector3Double pressureImpulse{};
        Vector3Double gravityImpulse{};
        double absoluteImpulse = 0;
        for (std::size_t owner = 0; owner < step.report.work.size(); ++owner) {
            if (layerOf(owner) == layer) {
                const auto& work = step.report.work[owner];
                pressureImpulse = world::addVectors(pressureImpulse, work.pressureImpulseKilogramMetersPerSecond);
                absoluteImpulse += world::computeVectorLength(work.pressureImpulseKilogramMetersPerSecond);
                gravityImpulse = world::addVectors(gravityImpulse, work.gravityImpulseKilogramMetersPerSecond);
            }
        }
        require(absoluteImpulse > 0, "positive gas pressure did not move free surfaces");
        compare(pressureImpulse, {}, rounding * absoluteImpulse, "pressure impulse over vacuum (N s)");
        const double attraction = (layer == 0 ? 1 : -1) * gravityImpulse.coordinateZ;
        const double scale =
            gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * 750 * 750 * seconds;
        require(attraction > scale * 0.49 / 8 && attraction < scale / (0.49 * 0.49),
                "gravity missing or excessive across gap");
        const double initial = layer == 0 ? 1500 : -1500;
        compare(inventories[layer].momentumKilogramMetersPerSecond, world::addVectors({0, 0, initial}, gravityImpulse),
                rounding * 1500, "free layer momentum including only gravity (kg m/s)");
        std::printf("layer %zu | gap %.12g m | net pressure %.3g N s | attraction %.12g N s\n", layer,
                    distance.lowerMeters, world::computeVectorLength(pressureImpulse), attraction);
    }
}

motion::MotionResult balancedStep(const world::MatterView& start, double seconds) {
    const auto before = measureLayers(*start->fields);
    const auto gravity = checked(motion::evaluateMotionGravity(start->fields), "initial gravitational energy");
    const auto revision = start->fields->revision + 1;
    auto result = checked(motion::advanceMotion(start, revision, seconds, recoverReferenceGas),
                          std::format("advance S01 layers by {} s", seconds));
    require(result.matter && result.matter->fields && result.matter->fields->revision == revision &&
                result.mechanics.field && result.mechanics.field->fields == result.matter->fields,
            "motion lost the material revision or the S05 source");
    compare(result.report.elapsedSeconds, seconds, rounding * seconds, "covered interval (s)");
    const auto& fields = *result.matter->fields;
    require(fields.extents.size() == start->fields->extents.size() &&
                fields.componentOffsets == start->fields->componentOffsets &&
                fields.components == start->fields->components,
            "motion changed a Lagrangian owner's components");
    require(result.report.substeps > 0 && result.report.work.size() == fields.extents.size(),
            "missing layer substeps or impulse data");
    const auto after = measureLayers(*result.matter->fields);
    const auto sum = [](const LayerPair& pair, auto member) {
        return world::addVectors(pair[0].*member, pair[1].*member);
    };
    compare(sum(after, &LayerTotals::momentumKilogramMetersPerSecond), {}, rounding * 12000,
            "isolated momentum (kg m/s)");
    compare(sum(after, &LayerTotals::angularMomentumKilogramMetersSquaredPerSecond), {}, rounding * 12000,
            "isolated angular momentum (kg m^2/s)");
    compare(sum(after, &LayerTotals::firstMomentKilogramMeters), {}, rounding * 1500,
            "fixed centre of mass moment (kg m)");
    const double internal =
        after[0].internalJoules - before[0].internalJoules + after[1].internalJoules - before[1].internalJoules;
    const double kinetic =
        after[0].kineticJoules - before[0].kineticJoules + after[1].kineticJoules - before[1].kineticJoules;
    const double potential = result.mechanics.potentialEnergyJoules - gravity.mechanics.potentialEnergyJoules;
    const double residual = internal + kinetic + potential;
    constexpr double arithmeticJoules = rounding * 8000;
    const auto& balance = result.report.balance;
    compare(balance.kineticEnergyChangeJoules, kinetic, arithmeticJoules, "reported kinetic change (J)");
    compare(balance.internalEnergyChangeJoules, internal, arithmeticJoules, "reported internal change (J)");
    compare(balance.potentialEnergyChangeJoules, potential, arithmeticJoules, "reported gravity change (J)");
    compare(balance.energyResidualJoules, residual, arithmeticJoules, "reported total residual (J)");
    const double exchange = std::max({std::abs(kinetic), std::abs(internal), std::abs(potential)});
    compare(residual, 0, arithmeticJoules + motion::MotionLimits{}.maximumRelativeError * exchange,
            "isolated energy residual (J)");
    require(after[0].firstMomentKilogramMeters.coordinateZ < 0 && after[1].firstMomentKilogramMeters.coordinateZ > 0,
            "the two material layers crossed");
    const auto distance = clearance(result.matter);
    std::printf("layers %.12g s | %zu substeps | gap [%.12g, %.12g] m | exchange %.12g J | residual %+.3g J\n", seconds,
                result.report.substeps, distance.lowerMeters, distance.upperMeters, exchange, residual);
    return result;
}

void checkReopening(const motion::MotionResult& rebound, const motion::MotionResult& separated) {
    const auto impact = clearance(rebound.matter);
    const auto later = clearance(separated.matter);
    require(impact.lowerMeters > rounding && later.lowerMeters > impact.upperMeters + 2 * rounding,
            std::format("expected reopening after impact, gaps [{}, {}] then [{}, {}] m", impact.lowerMeters,
                        impact.upperMeters, later.lowerMeters, later.upperMeters));
}
} // namespace

void checkLayerDynamics() {
    checkTriangularContact();
    const auto closing = facingLayers(0.5, 2);
    checkSweep(closing);
    checkFreeSurfaces(balancedStep(closing, 1.0 / 1024));
    constexpr double initialGapMeters = 1.0 / 1024;
    constexpr double approachMetersPerSecond = 2;
    constexpr double nominalContactSeconds = initialGapMeters / (2 * approachMetersPerSecond);
    const auto touching = facingLayers(0, approachMetersPerSecond);
    const auto reflected = balancedStep(touching, nominalContactSeconds / 2);
    checkReopening(reflected, balancedStep(reflected.matter, nominalContactSeconds / 2));
    const auto start = facingLayers(initialGapMeters, approachMetersPerSecond);
    const auto approaching = balancedStep(start, nominalContactSeconds / 2);
    const auto remaining = clearance(approaching.matter);
    require(remaining.lowerMeters > rounding && remaining.upperMeters < initialGapMeters - rounding,
            "layers failed to approach across a gap");
    const auto rebound = balancedStep(approaching.matter, nominalContactSeconds);
    const auto separated = balancedStep(rebound.matter, nominalContactSeconds / 2);
    checkReopening(rebound, separated);
    checkMovingImpact();
}
} // namespace derivean::simulation::test::motionReference::layers

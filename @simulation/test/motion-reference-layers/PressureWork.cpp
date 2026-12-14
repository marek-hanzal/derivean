#include "LayerChecks.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MaterialPointInput mixture(double offset, double length) {
    // S04 at 27.246 GPa and 3500 K. Hold the original input bits fixed across recovery changes.
    const double scale = length * length * length;
    const double mass = 722.96618139221391 * scale;
    const double outer = offset + length;
    const world::MaterialVolume extent{
        {{{offset, offset, offset}, {outer, offset, offset}, {offset, outer, offset}, {offset, offset, outer}}}};
    return {extent,
            {{thermodynamics::ironComponent, 0.3 * mass}, {thermodynamics::forsteriteComponent, 0.7 * mass}},
            2127681698.9937918 * scale,
            {}};
}

world::MatterView incomingSimplex(double offset) {
    const std::array points{mixture(offset, 1)};
    const std::array volumes{points.front().extent};
    const auto layout = checked(motion::motionLayout(volumes), "layout for pressure reversal");
    const auto base = checked(world::makeMatterView(points, 474, layout), "store pressure reversal");
    const std::array<motion::CornerVectors, 1> velocities{
        motion::CornerVectors{{{}, {-152, 0, 0}, {0, -202, 0}, {0, 0, -402}}}};
    return checked(motion::storeMotion(*base->fields, 474, volumes, velocities, {}, layout), "set incoming velocities");
}

void checkReversal() {
    const auto start = incomingSimplex(0);
    const auto& initial = *start->fields;
    const auto result = checked(motion::advanceMotion(start, 475, 2.e-6), "advance through pressure reversal");
    const auto& fields = *result.matter->fields;
    const double change =
        materialVolumeCubicMeters(fields.extents.front()) - materialVolumeCubicMeters(initial.extents.front());
    const double heating = fields.internalEnergyJoules.front() - initial.internalEnergyJoules.front();
    require(change < 0 && heating > 0 && result.report.substeps > 1,
            std::format("unresolved compression in 2 microseconds, volume change {} m^3, internal change {} J", change,
                        heating));
    // Integrate in volume, independently of the velocity work. At the final strain the
    // isentropic reference differs from this first-order estimate by under 0.001% (motion-work.md).
    const double expected = -27.246e9 * change;
    compare(heating, expected, motion::MotionLimits{}.maximumRelativeError * expected,
            "adiabatic compression through reversal (J)");
    compare(result.report.work.front().pressureWorkJoules, heating, rounding * initial.internalEnergyJoules.front(),
            "pressure work through reversal (J)");
}

void checkStationaryCorner() {
    const auto start = incomingSimplex(3'600'000);
    const auto result = checked(motion::advanceMotion(start, 475, 1.e-9), "resolved deformation at a fixed corner");
    const auto& initial = start->fields->extents.front();
    const auto& final = result.matter->fields->extents.front();
    require(final.cornersMeters.front() == initial.cornersMeters.front(),
            "expected the first corner to round in place");
    for (std::size_t corner = 1; corner < 4; ++corner) {
        require(final.cornersMeters[corner] != initial.cornersMeters[corner], "lost a moving corner");
    }
    require(materialVolumeCubicMeters(final) < materialVolumeCubicMeters(initial) &&
                result.matter->fields->internalEnergyJoules.front() > start->fields->internalEnergyJoules.front(),
            "a stationary corner suppressed compression or heating");
}

void checkUnresolvedGeometry() {
    const std::array points{mixture(3'600'000, 1), mixture(-64, 20)};
    const std::array volumes{points.front().extent, points.back().extent};
    const auto layout = checked(motion::motionLayout(volumes), "layout for unresolved pressure work");
    const auto start = checked(world::makeMatterView(points, 474, layout), "store unresolved pressure work");
    const auto result = motion::advanceMotion(start, 475, 1.e-9);
    require(!result && result.error().point == 0 && !result.error().retrySeconds &&
                result.error().elapsedSeconds == 1.e-9 && result.error().reason.contains("coordinate resolution") &&
                start->fields->revision == 474 &&
                start->fields->extents.front().cornersMeters == volumes.front().cornersMeters &&
                start->fields->internalEnergyJoules.front() == points.front().internalEnergyJoules,
            "neighbour masked pressure work on a stationary tetrahedron");
}
} // namespace

void checkPressureWork() {
    checkReversal();
    checkStationaryCorner();
    checkUnresolvedGeometry();
}
} // namespace derivean::simulation::test::motionReference::layers

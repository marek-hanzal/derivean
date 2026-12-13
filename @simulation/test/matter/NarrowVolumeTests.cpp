#include "SimulationTestSupport.hpp"
#include "matter/ControlVolumes.hpp"

namespace derivean::simulation::test {
namespace {
using namespace world;

void checkNarrowBox(int& failures, const MatterView& view, SpaceBox box, double fraction) {
    const auto reading = readVolume(view, box).value();
    const double expectedMass = 3000 * boxVolume(box) * fraction;
    requireSimulationNear(failures, "narrow query occupied fraction", reading.occupiedCubicMeters / boxVolume(box),
                          fraction, 1e-13, "volume fraction");
    requireSimulationNear(failures, "narrow query mass", totalMassKilograms(reading) / expectedMass, 1, 1e-13,
                          "mass ratio");
    requireSimulationNear(failures, "narrow query energy", reading.internalEnergyJoules / expectedMass, 2, 1e-13,
                          "J/kg");
    requireSimulationNear(failures, "narrow query momentum",
                          reading.momentumKilogramMetersPerSecond.coordinateZ / expectedMass, -1, 1e-13, "m/s");
    requireSimulationNear(failures, "narrow query mixture",
                          reading.components.empty() ? 0 : reading.components[0].kilograms / expectedMass, 0.75, 1e-13,
                          "mass fraction");
}
} // namespace

int runNarrowVolumeTests() {
    int failures = 0;
    // Shifting a tangent box by one representable step leaves a similar
    // simplex with all three edges equal to the shift.
    const MaterialVolume simplex{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    for (double shift : {-0x1p-54, 0.0, 0x1p-55, 0x1p-40, 0x1p-12}) {
        const double occupied = intersectVolume(simplex, {{0.25 - shift, 0.25, 0.5}, {1, 1, 1}});
        if (shift > 0) {
            requireSimulationNear(failures, "corner intersection", occupied / (shift * shift * shift / 6), 1, 1e-13,
                                  "volume ratio");
        } else {
            requireSimulationCondition(failures, occupied == 0, "separated or tangent box is empty");
        }
    }
    constexpr double left = -6250000;
    constexpr double right = 6000000;
    constexpr double height = 1000000;
    constexpr double center = -6000000;
    constexpr double mass = 500 * (right - left) * height * height;
    const std::array corners{Vector3Double{right, 0, 0}, Vector3Double{left, 0, 0}, Vector3Double{left, height, 0},
                             Vector3Double{left, 0, height}};
    SpatialLayout layout{{{left, 0, 0}, {right, height, height}}, height, 10000};
    std::array<unsigned, 4> order{0, 1, 2, 3};
    do {
        MaterialVolume tetrahedron{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            tetrahedron.cornersMeters[corner] = corners[order[corner]];
        }
        MatterView current;
        const ControlPoints points{{tetrahedron, {{0, 0.75 * mass}, {1, 0.25 * mass}}, 2 * mass, {0, 0, -mass}}};
        commitMatter(current, points, layout).value();
        for (double spacing : {height, height / 4}) {
            layout.cellWidthMeters = spacing;
            const auto view = rebuildIndex(current, layout).value();
            for (double radius : {0x1p-30, 0x1.8p-29, 0.0625}) {
                const double lower = center - radius;
                const double upper = center + radius;
                checkNarrowBox(failures, view, {{lower, 32768, 32768}, {upper, 65536, 65536}}, 1);
                checkNarrowBox(failures, view,
                               {{lower, 49152 - radius, 49152 - radius}, {upper, 49152 + radius, 49152 + radius}}, 1);
                // The y=0 face cuts exactly half of this box.
                checkNarrowBox(failures, view, {{lower, -radius, 32768}, {upper, radius, 65536}}, 0.5);
            }
        }
    } while (std::next_permutation(order.begin(), order.end()));
    return failures;
}
} // namespace derivean::simulation::test

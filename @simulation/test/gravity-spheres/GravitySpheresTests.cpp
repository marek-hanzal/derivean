#include "gravity-spheres/IronChecks.hpp"
#include "gravity-spheres/RadialChecks.hpp"

namespace derivean::simulation::test {
namespace gravitySpheres {
namespace {
void checkBindingEnergy(int& failures) {
    const auto points = radialInventory(Shape::solid, 1);
    const auto matter = checked(world::makeMatterView(points, 1, sphereLayout()), "80-point sphere");
    const auto field = checked(gravity::assembleGravityField(matter->fields), "80-point sphere");
    const auto mechanics = checked(gravityMechanics(field), "80-point binding energy");
    const auto surface = boundary(matter->fields->extents, Shape::solid);
    // Each of the 20 congruent parent faces contributes the same integral. The dilation derivative is 5 U.
    const auto energy = [&](unsigned panels) {
        return 4 * integrateBoundary(Surface(surface).first(4), surface, densityKilogramsPerCubicMeter, panels)
                       .dilationJoules;
    };
    const double smooth = -3 * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms *
                          massKilograms / (5 * sphereRadiusMeters());
    // Independent rounded values at the specified mass, density and nominal G (docs/gravity-spheres.md).
    requireSimulationNear(failures, "smooth radius", sphereRadiusMeters(), 841945.15, 0.005, "m");
    requireSimulationNear(failures, "smooth surface",
                          computeVectorLength(idealSample(1, Shape::solid).accelerationMetersPerSecondSquared),
                          0.941539, 5e-7, "m/s^2");
    requireSimulationNear(failures, "smooth binding energy", smooth, -4.75634e27, 5e21, "J");
    const double reference = energy(2);
    requireSimulationNear(failures, "80-point binding energy, 1 vs 2 panels", energy(1), reference,
                          2e-7 * std::abs(reference), "J");
    requireSimulationNear(failures, "80-point binding energy vs shape", mechanics.potentialEnergyJoules, reference,
                          5e-6 * std::abs(reference), "J");
    requireSimulationNear(failures, "80-point binding energy vs smooth", mechanics.potentialEnergyJoules, smooth,
                          4e-4 * std::abs(smooth), "J");
    checkVector(failures, "80-point sphere resultant", totalForce(mechanics.volumes), {}, 2e8, "N");
}
} // namespace
} // namespace gravitySpheres

void checkGravityPartition(int& failures);

int runGravitySpheresTests() {
    using namespace gravitySpheres;
    int failures = 0;
    checkRadialField(failures, Shape::solid, solidProbes);
    checkRadialField(failures, Shape::shell, shellProbes);
    checkBindingEnergy(failures);
    checkIronPairs(failures);
    checkGravityPartition(failures);

    return failures;
}
} // namespace derivean::simulation::test

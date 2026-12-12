#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "formation/fn/PrecursorMantle.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::test {

int runFormationTests() {
    int failures = 0;
    // Independent integration in radius with DOP853 to the core mass crossing.
    // 50 and 25 km ceilings agree to better than 1e-9 relative.
    const auto hot = formation::integratePrecursorMantle(5.7810896e24, 0.968 * 4.0301e24, 6434244.128219537, 3160.0);
    const auto cold = formation::integratePrecursorMantle(5.7810896e24, 0.968 * 4.0301e24, 6434244.128219537, 1100.0);
    if (!hot || !cold) {
        requireSimulationCondition(failures, false, "Precursor isentropes cover the target");
        return failures;
    }
    requireSimulationNear(failures, "Hot core boundary radius", hot->radiusMeters, 3462030.3080, 0.1, "m");
    requireSimulationNear(failures, "Hot core boundary pressure", hot->pressurePascals, 1.25198112546e11, 1.0e4, "Pa");
    requireSimulationNear(failures, "Hot mantle energy", hot->internalEnergyJoules, 1.15379566626e31, 1.2e24, "J");
    requireSimulationNear(failures, "Cold mantle energy", cold->internalEnergyJoules, 6.7903307963e30, 6.8e23, "J");
    requireSimulationCondition(failures,
                               !formation::integratePrecursorMantle(1e24, 1e24, 2e6, 3160.0) &&
                                   !formation::integratePrecursorMantle(1e24, 6e23, 2e6, 2200.0) &&
                                   !formation::integratePrecursorMantle(1e24, 6e23, 1e5, 1100.0),
                               "Reject empty core, unknown isentrope and excessive pressure");
    const auto contact = formation::buildPreImpactState(42, 5.9722e24);
    if (!contact) {
        requireSimulationCondition(failures, false, "Build two terrestrial precursors at first contact");
        return failures;
    }
    // Compute kinetic energy from the two individual barycentric velocities.
    const auto nextGeometry = formation::buildPreImpactState(42, 5.9722e24, 1);
    requireSimulationCondition(failures,
                               nextGeometry && nextGeometry->collisionCandidate == 1 &&
                                   nextGeometry->angleRadians != contact->angleRadians &&
                                   nextGeometry->target.massKilograms != contact->target.massKilograms &&
                                   nextGeometry->contactNormal.coordinateX == contact->contactNormal.coordinateX &&
                                   nextGeometry->contactNormal.coordinateY == contact->contactNormal.coordinateY &&
                                   nextGeometry->contactNormal.coordinateZ == contact->contactNormal.coordinateZ &&
                                   nextGeometry->target.mantleEntropyJoulesPerKilogramKelvin ==
                                       contact->target.mantleEntropyJoulesPerKilogramKelvin &&
                                   nextGeometry->impactor.mantleEntropyJoulesPerKilogramKelvin ==
                                       contact->impactor.mantleEntropyJoulesPerKilogramKelvin,
                               "Seed 42, collision 1 changes only the collision geometry and mass split");
    if (nextGeometry) {
        for (std::size_t element = 0; element < chemistry::elementCount; ++element) {
            const double supplied =
                contact->target.silicateElements[element] + contact->impactor.silicateElements[element];
            const double alternative =
                nextGeometry->target.silicateElements[element] + nextGeometry->impactor.silicateElements[element];
            requireSimulationNear(failures, "Seed 42, same element across collision candidates", alternative, supplied,
                                  std::max(1., supplied) * 1.e-15, "kg");
        }
    }
    const auto& target = contact->target;
    const auto& impactor = contact->impactor;
    const double speed = contact->relativeSpeedMetersPerSecond;
    const double primarySpeed = impactor.massKilograms * speed / 5.9722e24;
    const double secondarySpeed = speed - primarySpeed;
    const double independentKinetic = 0.5 * (target.massKilograms * primarySpeed * primarySpeed +
                                             impactor.massKilograms * secondarySpeed * secondarySpeed);
    requireSimulationNear(failures, "Seed 42 contact speed", speed, 9552.44535352425, 1e-7, "m/s");
    requireSimulationNear(failures, "Barycentric kinetic energy", contact->kineticEnergyJoules / independentKinetic,
                          1.0, 1e-13, "relative");
    requireSimulationNear(failures, "Parabolic orbital energy",
                          (independentKinetic + contact->mutualPotentialEnergyJoules) / independentKinetic, 0.0, 1e-13,
                          "relative");
    requireSimulationNear(failures, "Precursor mass", (target.massKilograms + impactor.massKilograms) / 5.9722e24, 1.0,
                          1e-13, "relative");
    requireSimulationCondition(failures,
                               !formation::buildPreImpactState(0, 0.0) &&
                                   !formation::buildPreImpactState(42, std::numeric_limits<double>::quiet_NaN()),
                               "Reject impossible formation inputs");
    return failures;
}

} // namespace derivean::simulation::test

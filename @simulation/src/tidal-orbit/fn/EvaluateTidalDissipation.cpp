#include "tidal-orbit/fn/EvaluateTidalDissipation.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/TidalSpin.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <algorithm>

namespace derivean::simulation::astronomy {

TidalDissipationResult evaluateTidalDissipation(const PlanetaryOrbitConfiguration& configuration,
                                                double startGeologicalAgeSeconds, double durationSeconds) noexcept {
    if (!configuration.enableTidalSpinEvolution || !(durationSeconds > 0.0) ||
        !(configuration.earthMomentOfInertiaKilogramMetersSquared > 0.0) || !(configuration.earthMassKilograms > 0.0) ||
        !(configuration.moonMassKilograms > 0.0)) {
        return {};
    }

    const DoubleDoubleValue startAge = makeDoubleDouble(std::max(0.0, startGeologicalAgeSeconds));
    const DoubleDoubleValue endAge = addDoubleDouble(startAge, makeDoubleDouble(durationSeconds));
    const auto startState = evaluateTidalSpinStateDoubleDouble(configuration, startAge);
    const auto endState = evaluateTidalSpinStateDoubleDouble(configuration, endAge);

    const DoubleDoubleValue halfMomentOfInertia =
        makeDoubleDouble(0.5 * configuration.earthMomentOfInertiaKilogramMetersSquared);
    const DoubleDoubleValue spinDifference = subtractDoubleDouble(startState.spinAngularVelocityRadiansPerSecond,
                                                                  endState.spinAngularVelocityRadiansPerSecond);
    const DoubleDoubleValue spinSum =
        addDoubleDouble(startState.spinAngularVelocityRadiansPerSecond, endState.spinAngularVelocityRadiansPerSecond);
    const DoubleDoubleValue rotationalLoss =
        multiplyDoubleDouble(halfMomentOfInertia, multiplyDoubleDouble(spinDifference, spinSum));

    const DoubleDoubleValue gravitationalConstant =
        makeDoubleDouble(gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared);
    const DoubleDoubleValue massProduct =
        makeDoubleDoubleFromProduct(configuration.earthMassKilograms, configuration.moonMassKilograms);
    const DoubleDoubleValue halfOrbitalFactor =
        multiplyDoubleDouble(makeDoubleDouble(0.5), multiplyDoubleDouble(gravitationalConstant, massProduct));
    const DoubleDoubleValue distanceDelta =
        subtractDoubleDouble(endState.earthMoonDistanceMeters, startState.earthMoonDistanceMeters);
    const DoubleDoubleValue distanceProduct =
        multiplyDoubleDouble(startState.earthMoonDistanceMeters, endState.earthMoonDistanceMeters);
    const DoubleDoubleValue orbitalGain =
        multiplyDoubleDouble(halfOrbitalFactor, divideDoubleDouble(distanceDelta, distanceProduct));

    const double rotationalLossJoules = toDoubleValue(rotationalLoss);
    const double orbitalGainJoules = toDoubleValue(orbitalGain);
    const double dissipatedJoules = std::max(0.0, toDoubleValue(subtractDoubleDouble(rotationalLoss, orbitalGain)));

    return {
        .dissipatedEnergyJoules = dissipatedJoules,
        .meanDissipationPowerWatts = dissipatedJoules / durationSeconds,
        .rotationalKineticEnergyLossJoules = rotationalLossJoules,
        .orbitalMechanicalEnergyGainJoules = orbitalGainJoules,
        .startEarthMoonDistanceMeters = toDoubleValue(startState.earthMoonDistanceMeters),
        .endEarthMoonDistanceMeters = toDoubleValue(endState.earthMoonDistanceMeters),
        .startSpinAngularVelocityRadiansPerSecond = toDoubleValue(startState.spinAngularVelocityRadiansPerSecond),
        .endSpinAngularVelocityRadiansPerSecond = toDoubleValue(endState.spinAngularVelocityRadiansPerSecond),
    };
}

} // namespace derivean::simulation::astronomy

#include "atmosphere/fixture/AtmosphereCirculationExperiment.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereGlobalCirculationAndRotation(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double earthAngularVelocityRadiansPerSecond = 7.2921159e-5;
    constexpr int spinUpSimulatedDays = 10;

    const ZonalCirculationSummary prograde =
        runHeldSuarezCirculationExperiment(graphicsDevice, earthAngularVelocityRadiansPerSecond, spinUpSimulatedDays);
    const ZonalCirculationSummary nonRotating =
        runHeldSuarezCirculationExperiment(graphicsDevice, 0.0, spinUpSimulatedDays);
    const ZonalCirculationSummary retrograde =
        runHeldSuarezCirculationExperiment(graphicsDevice, -earthAngularVelocityRadiansPerSecond, spinUpSimulatedDays);

    const bool progradeValid =
        prograde.succeeded &&
        prograde.tropicalLowerZonalMetersPerSecond < -1.0 &&
        prograde.midlatitudeLowerZonalMetersPerSecond > 0.3 &&
        prograde.upperJetZonalMetersPerSecond > 5.0 &&
        prograde.upperJetZonalMetersPerSecond > 2.0 * prograde.midlatitudeLowerZonalMetersPerSecond &&
        prograde.tropicalLowerMeridionalNorthMetersPerSecond < -0.2 &&
        prograde.tropicalLowerMeridionalSouthMetersPerSecond > 0.2 &&
        prograde.tropicalUpperMeridionalNorthMetersPerSecond > 0.2 &&
        prograde.tropicalUpperMeridionalSouthMetersPerSecond < -0.2 &&
        std::abs(prograde.relativeMassDrift) < 1.0e-8 &&
        std::abs(prograde.relativeEnergyDrift) < 1.0e-8;

    const bool nonRotatingValid =
        nonRotating.succeeded &&
        nonRotating.tropicalLowerMeridionalNorthMetersPerSecond < -0.5 &&
        nonRotating.tropicalLowerMeridionalSouthMetersPerSecond > 0.5 &&
        nonRotating.tropicalUpperMeridionalNorthMetersPerSecond > 0.5 &&
        nonRotating.tropicalUpperMeridionalSouthMetersPerSecond < -0.5 &&
        std::abs(nonRotating.tropicalLowerZonalMetersPerSecond) < 0.2 &&
        std::abs(nonRotating.upperJetZonalMetersPerSecond) < 0.2 &&
        std::abs(nonRotating.relativeMassDrift) < 1.0e-8 &&
        std::abs(nonRotating.relativeEnergyDrift) < 1.0e-8;

    const double tradesMirrorError = std::abs(
        retrograde.tropicalLowerZonalMetersPerSecond + prograde.tropicalLowerZonalMetersPerSecond
    ) / std::max(std::abs(prograde.tropicalLowerZonalMetersPerSecond), 1.0);
    const double jetMirrorError = std::abs(
        retrograde.upperJetZonalMetersPerSecond + prograde.upperJetZonalMetersPerSecond
    ) / std::max(std::abs(prograde.upperJetZonalMetersPerSecond), 1.0);
    const bool retrogradeValid =
        retrograde.succeeded &&
        retrograde.tropicalLowerZonalMetersPerSecond > 1.0 &&
        retrograde.midlatitudeLowerZonalMetersPerSecond < -0.3 &&
        retrograde.upperJetZonalMetersPerSecond < -5.0 &&
        retrograde.tropicalLowerMeridionalNorthMetersPerSecond < -0.2 &&
        retrograde.tropicalUpperMeridionalNorthMetersPerSecond > 0.2 &&
        tradesMirrorError < 0.05 &&
        jetMirrorError < 0.05 &&
        std::abs(retrograde.relativeMassDrift) < 1.0e-8 &&
        std::abs(retrograde.relativeEnergyDrift) < 1.0e-8;

    std::printf(
        "[test-atmosphere-dynamics] circulation (+Omega/0/-Omega, %dd): "
        "trades=%+.2f/%+.2f/%+.2f midlatitude=%+.2f/%+.2f/%+.2f upperJet=%+.2f/%+.2f/%+.2f "
        "hadleyNorth(lower/upper)=%+.2f/%+.2f m/s\n",
        spinUpSimulatedDays,
        prograde.tropicalLowerZonalMetersPerSecond,
        nonRotating.tropicalLowerZonalMetersPerSecond,
        retrograde.tropicalLowerZonalMetersPerSecond,
        prograde.midlatitudeLowerZonalMetersPerSecond,
        nonRotating.midlatitudeLowerZonalMetersPerSecond,
        retrograde.midlatitudeLowerZonalMetersPerSecond,
        prograde.upperJetZonalMetersPerSecond,
        nonRotating.upperJetZonalMetersPerSecond,
        retrograde.upperJetZonalMetersPerSecond,
        prograde.tropicalLowerMeridionalNorthMetersPerSecond,
        prograde.tropicalUpperMeridionalNorthMetersPerSecond
    );

    if (!progradeValid || !nonRotatingValid || !retrogradeValid) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (global circulation): prograde=%d nonRotating=%d retrograde=%d "
            "mirrorError(trades/jet)=%.3e/%.3e\n",
            progradeValid ? 1 : 0,
            nonRotatingValid ? 1 : 0,
            retrogradeValid ? 1 : 0,
            tradesMirrorError,
            jetMirrorError
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::atmosphere

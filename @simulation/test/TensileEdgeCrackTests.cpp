#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"
#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using edgeCrackTension::evaluateTensileEdgeCrack;

constexpr edgeCrackTension::TensileEdgeCrackSpecimen specimen{
    .thicknessMeters = 1.0,
    .frontWidthMeters = 2.0,
    .startingDepthFraction = 0.3,
    .planeStrainModulusPascals = 1.0e6,
    .toughnessPascalRootMeters = 1.0,
};

[[nodiscard]] bool near(double actual, double expected, double tolerance = 1.0e-12) {
    return std::abs(actual - expected) < tolerance;
}

[[nodiscard]] bool distinguishesClosureAndSubcriticalTension() {
    const auto closed = evaluateTensileEdgeCrack(specimen, -1.0);
    const auto held = evaluateTensileEdgeCrack(specimen, 1.0);
    const auto light = evaluateTensileEdgeCrack(specimen, 0.1);
    auto deeperThanFit = specimen;
    deeperThanFit.startingDepthFraction = 0.65;
    if (!closed || !held || !light) return false;

    const auto threshold = held->criticalDepthMeters;
    return near(closed->initialDepthMeters, closed->finalDepthMeters) && closed->initialIntensityPascalRootMeters == 0.0 &&
        !closed->criticalDepthMeters && held->finalDepthMeters == held->initialDepthMeters &&
        near(held->initialIntensityPascalRootMeters, 1.6136117083029557 / 2.0) &&
        threshold && *threshold > 0.3 && *threshold < 0.6 &&
        held->externalWorkJoules == 0.0 && held->fractureWorkJoules == 0.0 &&
        !light->criticalDepthMeters && !evaluateTensileEdgeCrack(deeperThanFit, 2.0);
}

[[nodiscard]] bool advancesAndAccountsForWorkAtFixedForce() {
    const auto grown = evaluateTensileEdgeCrack(specimen, 2.0);
    if (!grown) return false;
    auto cappedSpecimen = specimen;
    cappedSpecimen.startingDepthFraction = edgeCrackTension::maximumCalibratedCrackDepthFraction;
    const auto atCap = evaluateTensileEdgeCrack(cappedSpecimen, 2.0);

    // At 1 Pa remote tension the exact integral of x*Y(x)^2 over [0.3, 0.6]
    // is 1.0376058797622913. Multiply by pi*2/1e6 for the available release.
    constexpr double energyAvailable = 6.519470018365577e-6;
    constexpr double newSurfaceWork = 0.6e-6;
    return atCap && atCap->initialDepthMeters == grown->finalDepthMeters &&
        atCap->initialIntensityPascalRootMeters >= specimen.toughnessPascalRootMeters &&
        atCap->finalDepthMeters == atCap->initialDepthMeters &&
        atCap->externalWorkJoules == 0.0 && atCap->fractureWorkJoules == 0.0 &&
        near(grown->initialIntensityPascalRootMeters, 1.6136117083029557) &&
        near(grown->initialDepthMeters, 0.3) && near(grown->finalDepthMeters, 0.6) &&
        grown->criticalDepthMeters && *grown->criticalDepthMeters < 0.3 &&
        near(grown->elasticEnergyIncreaseJoules, energyAvailable, 1.0e-16) &&
        near(grown->fractureWorkJoules, newSurfaceWork, 1.0e-16) &&
        near(grown->excessReleaseJoules, energyAvailable - newSurfaceWork, 1.0e-16) &&
        near(grown->externalWorkJoules, grown->elasticEnergyIncreaseJoules + grown->fractureWorkJoules +
            grown->excessReleaseJoules, 1.0e-16);
}

} // namespace

int runTensileEdgeCrackTests() {
    const bool screen = distinguishesClosureAndSubcriticalTension();
    const bool growth = advancesAndAccountsForWorkAtFixedForce();
    std::printf("[tensile edge crack] closed and held=%d, advancing tip and work=%d\n", screen, growth);
    return !(screen && growth);
}

} // namespace derivean::simulation::test

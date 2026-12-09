#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"
#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using edgeCrackTension::evaluateTensileEdgeCrack;
using edgeCrackTension::evaluateRestrainedTensileEdgeCrack;
using RestrainedStatus = edgeCrackTension::RestrainedTensileEdgeCrackResponse::Status;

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

[[nodiscard]] bool keepsClosedOrSubcriticalTipsAndReachesFitLimit() {
    constexpr double compliantFrame = 1.0e-5;
    const auto closed = evaluateRestrainedTensileEdgeCrack(specimen, -2.0, compliantFrame);
    const auto held = evaluateRestrainedTensileEdgeCrack(specimen, 1.0, compliantFrame);
    const auto limit = evaluateRestrainedTensileEdgeCrack(specimen, 2.0, compliantFrame);
    if (!closed || !held || !limit) return false;
    // The light load would be supercritical at sixty percent, but cannot propagate from its starting tip.
    return closed->status == RestrainedStatus::Held && closed->initialOpeningForceNewtons == 0.0 &&
        held->status == RestrainedStatus::Held && held->finalDepthMeters == held->initialDepthMeters &&
        held->elasticEnergyReleasedJoules == 0.0 && limit->status == RestrainedStatus::FitLimit &&
        limit->finalDepthMeters == edgeCrackTension::maximumCalibratedCrackDepthFraction &&
        limit->initialOpeningForceNewtons < 2.0 && limit->forceDropNewtons > 0.0 &&
        limit->finalIntensityPascalRootMeters > specimen.toughnessPascalRootMeters &&
        !evaluateRestrainedTensileEdgeCrack(specimen, 2.0, 0.0);
}

[[nodiscard]] bool arrestsAndBalancesEnergyAtFixedEnds() {
    const auto stopped = evaluateRestrainedTensileEdgeCrack(specimen, 2.0, 5.0e-7);
    // Independent high-precision polynomial integration and the direct difference of stored energies at D = 1 µm.
    constexpr double referenceRelease = 2.342421201272159e-7;
    constexpr double referenceFracture = 2.204585814042206e-7;
    return stopped && stopped->status == RestrainedStatus::Arrested &&
        near(stopped->finalDepthMeters, 0.4102292907021103) &&
        near(stopped->initialOpeningForceNewtons, 1.2824710694614694) &&
        near(stopped->initialOpeningForceNewtons - stopped->forceDropNewtons, 0.8139868292070376) &&
        near(stopped->finalIntensityPascalRootMeters, specimen.toughnessPascalRootMeters) &&
        near(stopped->elasticEnergyReleasedJoules, referenceRelease, 1.0e-18) &&
        near(stopped->fractureWorkJoules, referenceFracture, 1.0e-18) &&
        near(stopped->excessReleaseJoules, referenceRelease - referenceFracture, 1.0e-18);
}

} // namespace

int runTensileEdgeCrackTests() {
    const bool screen = distinguishesClosureAndSubcriticalTension();
    const bool growth = advancesAndAccountsForWorkAtFixedForce();
    const bool restrained = keepsClosedOrSubcriticalTipsAndReachesFitLimit();
    const bool arrest = arrestsAndBalancesEnergyAtFixedEnds();
    std::printf("[tensile edge crack] closed and held=%d, advancing tip and work=%d, fixed ends=%d, arrest and balance=%d\n",
        screen, growth, restrained, arrest);
    return !(screen && growth && restrained && arrest);
}

} // namespace derivean::simulation::test

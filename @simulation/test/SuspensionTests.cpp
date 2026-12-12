#include "SimulationTestSupport.hpp"
#include "rheology/fn/Suspension.hpp"

namespace derivean::simulation::test {

int runSuspensionTests() {
    using namespace rheology;
    int failures = 0;
    SilicateLoad load;
    // Truby et al. (2015) table 1, syrup and glass bead sample 3P-7.
    // The reported total gas fraction .030 corresponds to .033 of the carrier.
    load.crystalSurface = EquantCrystalSurface::Smooth;
    load.crystalVolumeFraction = .102;
    load.bubbleVolumeFraction = .030;
    load.shearRatePerSecond = 1.;
    SilicateResponse unknown;
    unknown.liquidViscosityPascalSeconds = 61.7;
    evaluateSuspension(load, unknown);
    requireSimulationCondition(failures, !unknown.effectiveViscosityPascalSeconds,
                               "Unknown bubble capillarity suppresses suspension viscosity");
    load.bubbleRadiusMeters = 122.e-6;
    load.surfaceTensionNewtonsPerMeter = .08;
    SilicateResponse sample;
    sample.liquidViscosityPascalSeconds = 61.7;
    evaluateSuspension(load, sample);
    requireSimulationNear(failures, "Truby 3P-7, 1/s, measured reference ±1 standard deviation",
                          sample.effectiveViscosityPascalSeconds.value_or(-1.), 89.2, .4, "Pa s");
    load.shearRatePerSecond = 12.;
    SilicateResponse deformed;
    deformed.liquidViscosityPascalSeconds = 61.7;
    evaluateSuspension(load, deformed);
    requireSimulationCondition(failures,
                               !deformed.effectiveViscosityPascalSeconds &&
                                   deformed.suspensionReferenceViscosityPascalSeconds.has_value(),
                               "High capillarity invalidates the effective response but not the low-rate observation");

    // Sample 3P-23 contains bubbles alone. The flow index still differs from one.
    load.crystalVolumeFraction = 0.;
    load.bubbleVolumeFraction = .213;
    load.bubbleRadiusMeters = 229.e-6;
    load.shearRatePerSecond = .5;
    const auto measure = [&] {
        SilicateResponse response;
        response.liquidViscosityPascalSeconds = 58.1;
        evaluateSuspension(load, response);
        return response;
    };
    const auto bubbles = measure();
    requireSimulationNear(failures, "Truby 3P-23 flow index", bubbles.suspensionFlowIndex.value_or(-1.), .926, .004,
                          "dimensionless");
    requireSimulationNear(failures, "Truby 3P-23 half rate", bubbles.effectiveViscosityPascalSeconds.value_or(-1.),
                          58.1 / .787 * std::pow(.5, -.071142), 1.e-11, "Pa s");
    load.shearRatePerSecond = 0.;
    const auto resting = measure();
    requireSimulationCondition(failures, !resting.effectiveViscosityPascalSeconds && resting.shearStressPascals == 0.,
                               "Bubble suspension at rest has no finite power-law viscosity");
    load.crystalVolumeFraction = .45;
    load.bubbleVolumeFraction = .1;
    load.bubbleRadiusMeters = 10.e-6;
    load.shearRatePerSecond = .5;
    const auto dense = measure();
    requireSimulationCondition(failures,
                               dense.suspensionReferenceViscosityPascalSeconds && !dense.suspensionFlowIndex &&
                                   !dense.effectiveViscosityPascalSeconds && !dense.shearStressPascals,
                               "Total suspension over half the volume has no calibrated flow index");
    return failures;
}

} // namespace derivean::simulation::test

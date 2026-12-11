#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/schema/SimulationClock.hpp"

#include <array>
#include <cmath>

namespace derivean::simulation::test {

int runSignedClockOffsetContinuityTests() {
    int failureCount = 0;

    // Signed offsets and clock rollover preserve tidal rotation and solar arc continuity at 9 Myr, 1 Gyr,
    // and 4.568 Gyr. Only elapsed time before the simulation origin is clamped (#132, #186).
    const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};

    bool negativeOffsetSymmetryValid = true;

    struct SignedLocalOffsetScenario {
        double epochSeconds;
        double stepSeconds;
    };

    const std::array<SignedLocalOffsetScenario, 3> signedLocalOffsetScenarios{{
        {9.0e6 * testCanonicalJulianYearSeconds, testCanonicalMicroStepSeconds},
        {1.0e9 * testCanonicalJulianYearSeconds, 0.01},
        {orbitConfiguration.tidalCalibrationHorizonSeconds, testCanonicalMicroStepSeconds},
    }};
    for (const SignedLocalOffsetScenario& scenario : signedLocalOffsetScenarios) {
        const time::SimulationClock minusTickClock =
            time::makeSimulationClock(scenario.epochSeconds, -scenario.stepSeconds);
        const time::SimulationClock zeroLocalClock = time::makeSimulationClock(scenario.epochSeconds, 0.0);
        const time::SimulationClock plusTickClock =
            time::makeSimulationClock(scenario.epochSeconds, scenario.stepSeconds);

        const auto minusTickState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, minusTickClock);
        const auto zeroLocalState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, zeroLocalClock);
        const auto plusTickState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, plusTickClock);

        const double negativeToZeroSpinStepRadians = wrapSignedAngleRadians(
            zeroLocalState.wrappedIntegratedSpinAngleRadians - minusTickState.wrappedIntegratedSpinAngleRadians);
        const double zeroToPositiveSpinStepRadians = wrapSignedAngleRadians(
            plusTickState.wrappedIntegratedSpinAngleRadians - zeroLocalState.wrappedIntegratedSpinAngleRadians);
        const double expectedSpinStepRadians =
            zeroLocalState.spinAngularVelocityRadiansPerSecond * scenario.stepSeconds;

        const double negativeToZeroSubsolarStepRadians = wrapSignedAngleRadians(
            zeroLocalState.wrappedSubsolarWestAngleRadians - minusTickState.wrappedSubsolarWestAngleRadians);
        const double zeroToPositiveSubsolarStepRadians = wrapSignedAngleRadians(
            plusTickState.wrappedSubsolarWestAngleRadians - zeroLocalState.wrappedSubsolarWestAngleRadians);

        const bool offsetsPreservePhase =
            std::abs(negativeToZeroSpinStepRadians - expectedSpinStepRadians) <= 1.0e-11 &&
            std::abs(zeroToPositiveSpinStepRadians - expectedSpinStepRadians) <= 1.0e-11 &&
            std::abs(negativeToZeroSpinStepRadians - zeroToPositiveSpinStepRadians) <= 1.0e-11 &&
            std::abs(negativeToZeroSubsolarStepRadians - zeroToPositiveSubsolarStepRadians) <= 1.0e-11;
        negativeOffsetSymmetryValid = negativeOffsetSymmetryValid && offsetsPreservePhase;
    }

    bool negativeTwoSumResidualValid = true;

    struct NegativeResidualScenario {
        double epochSeconds;
        double initialLocalSeconds;
        double rolloverAdvanceSeconds;
        int followUpTicks;
    };

    const std::array<NegativeResidualScenario, 2> residualScenarios{{
        {9.0e6 * testCanonicalJulianYearSeconds, testFullDaySeconds - 0.01, 0.05, 4},
        // At 4.568 Gyr the binary64 ULP is 32 s; advancing 26 s past an exact 32-s boundary rounds up to +32 s,
        // leaving a -6.0167 s TwoSum residual that crosses zero cleanly during 400 x (1/60 s) follow-up ticks.
        {orbitConfiguration.tidalCalibrationHorizonSeconds, testFullDaySeconds - testCanonicalMicroStepSeconds, 26.0,
         400},
    }};
    for (const NegativeResidualScenario& scenario : residualScenarios) {
        const time::SimulationClock beforeRolloverClock =
            time::makeSimulationClock(scenario.epochSeconds, scenario.initialLocalSeconds);
        const time::SimulationClock rolledNegativeResidualClock =
            time::advanceSimulationClock(beforeRolloverClock, scenario.rolloverAdvanceSeconds);
        if (!(rolledNegativeResidualClock.localSeconds < 0.0)) {
            negativeTwoSumResidualValid = false;
            continue;
        }

        const auto beforeRolloverState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, beforeRolloverClock);
        const auto rolledResidualState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, rolledNegativeResidualClock);
        const auto unrolledEquivalentState = astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration,
            time::makeSimulationClock(beforeRolloverClock.epochSeconds,
                                      beforeRolloverClock.localSeconds + scenario.rolloverAdvanceSeconds));
        const double actualRolloverSpinDeltaRadians =
            wrapSignedAngleRadians(rolledResidualState.wrappedIntegratedSpinAngleRadians -
                                   beforeRolloverState.wrappedIntegratedSpinAngleRadians);
        const double expectedRolloverSpinDeltaRadians =
            beforeRolloverState.spinAngularVelocityRadiansPerSecond * scenario.rolloverAdvanceSeconds;
        const double rolloverSubsolarDiscontinuityRadians =
            std::abs(wrapSignedAngleRadians(rolledResidualState.wrappedSubsolarWestAngleRadians -
                                            unrolledEquivalentState.wrappedSubsolarWestAngleRadians));
        if (std::abs(actualRolloverSpinDeltaRadians - expectedRolloverSpinDeltaRadians) > 1.0e-10 ||
            rolloverSubsolarDiscontinuityRadians > 1.0e-11) {
            negativeTwoSumResidualValid = false;
        }

        time::SimulationClock cursorClock = rolledNegativeResidualClock;
        bool crossedZeroLocal = false;
        for (int tickIndex = 0; tickIndex < scenario.followUpTicks; ++tickIndex) {
            const time::SimulationClock nextClock =
                time::advanceSimulationClock(cursorClock, testCanonicalMicroStepSeconds);
            if (cursorClock.localSeconds < 0.0 && nextClock.localSeconds >= 0.0) {
                crossedZeroLocal = true;
            }
            const auto cursorState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, cursorClock);
            const auto nextState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, nextClock);
            const double spinIncrementRadians = wrapSignedAngleRadians(nextState.wrappedIntegratedSpinAngleRadians -
                                                                       cursorState.wrappedIntegratedSpinAngleRadians);
            const double expectedSpinIncrementRadians =
                cursorState.spinAngularVelocityRadiansPerSecond * testCanonicalMicroStepSeconds;
            if (std::abs(spinIncrementRadians - expectedSpinIncrementRadians) > 1.0e-11) {
                negativeTwoSumResidualValid = false;
            }
            cursorClock = nextClock;
        }
        if (!crossedZeroLocal) {
            negativeTwoSumResidualValid = false;
        }
    }

    requireSimulationCondition(
        failureCount, negativeOffsetSymmetryValid && negativeTwoSumResidualValid,
        "Signed local clock offsets preserve tidal rotation and solar arc continuity at 9 Myr, 1 Gyr and 4.568 Gyr");

    constexpr double originProbeSeconds = 0.01;
    const auto originState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, time::SimulationClock{});
    const auto beforeOriginState = astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, time::makeSimulationClock(originProbeSeconds, -2.0 * originProbeSeconds));
    const auto afterOriginState = astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, time::makeSimulationClock(2.0 * originProbeSeconds, -originProbeSeconds));
    const double observedOriginSpinStepRadians =
        afterOriginState.wrappedIntegratedSpinAngleRadians - originState.wrappedIntegratedSpinAngleRadians;
    const double expectedOriginSpinStepRadians = originState.spinAngularVelocityRadiansPerSecond * originProbeSeconds;
    requireSimulationCondition(
        failureCount,
        originState.geologicalAgeSeconds == 0.0 && beforeOriginState.geologicalAgeSeconds == 0.0 &&
            beforeOriginState.wrappedIntegratedSpinAngleRadians == originState.wrappedIntegratedSpinAngleRadians &&
            afterOriginState.geologicalAgeSeconds == originProbeSeconds &&
            std::abs(observedOriginSpinStepRadians - expectedOriginSpinStepRadians) < 1.0e-11,
        "Tidal rotation clamps elapsed time before the simulation origin and integrates the first positive interval");

    return failureCount;
}

} // namespace derivean::simulation::test

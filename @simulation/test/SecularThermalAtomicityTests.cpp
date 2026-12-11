// Cohesive secular-thermal atomicity & step-halving suite (322 lines): validates atomic substep rejection,
// deterministic step-halving recovery, and cancellation/rollback invariants.
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/ExecuteSecularThermalSubstep.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/UpdateSecularEnergyLedger.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <limits>
#include <memory>

namespace derivean::simulation::test {
namespace {

// Construct a distorted copy of the L=4 grid whose Brinkman Helmholtz system does not converge within
// 96 CG iterations while small-dt skin, core, molecular-conduction, and vertical-mixing phases still succeed.
[[nodiscard]] std::shared_ptr<const sphere::VoronoiSphereGrid> buildNonConvergingConvectionTestGrid() {
    auto distortedGrid = std::make_shared<sphere::VoronoiSphereGrid>(sphere::buildVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, secularThermal::planetReferenceRadiusMeters));
    for (std::size_t edgeIndex = 0U; edgeIndex < distortedGrid->edges.size(); edgeIndex += 37U) {
        const double scale = std::pow(10.0, static_cast<double>(2U + (edgeIndex % 6U)));
        distortedGrid->edges[edgeIndex].edgeLengthMeters *= scale;
    }
    return distortedGrid;
}

} // namespace

int runSecularThermalAtomicityTests() {
    using namespace secularThermal;
    int failureCount = 0;
    const auto orbitConfiguration = astronomy::makePostImpactOrbitConfiguration();

    // 1. Forced convection CG failure and extreme skin-overflow failure must leave state bit-identical.
    const auto distortedGrid = buildNonConvergingConvectionTestGrid();
    SecularThermalConfiguration baseConfiguration{.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel};
    auto referenceState = initializeSecularThermalPlanet(baseConfiguration);
    referenceState.grid = distortedGrid;
    referenceState.rootMeanSquareMantleSpeedMetersPerSecond = 0.0;
    for (auto& cell : referenceState.cells) {
        cell.mantleConvectionPotentialPascals = 0.0;
        cell.mantleDynamicViscosityPascalSeconds = 12345.0;
    }

    auto interiorConfiguration = baseConfiguration.interiorConfiguration;
    interiorConfiguration.enableRadiogenicDecay = baseConfiguration.enableRadiogenicHeating;
    constexpr double tinyStepSeconds = 1.0e-3;

    SecularThermalSubstepWorkspace substepScratch(referenceState.cells.size());
    auto noConvectionControl = referenceState;
    noConvectionControl.configuration.enableMantleConvection = false;
    const bool thermalStagesSucceeded =
        executeSecularThermalSubstep(noConvectionControl, tinyStepSeconds, tinyStepSeconds, orbitConfiguration,
                                     interiorConfiguration, substepScratch);

    auto convectionFailState = referenceState;
    const bool convectionSubstepRejected =
        !executeSecularThermalSubstep(convectionFailState, tinyStepSeconds, tinyStepSeconds, orbitConfiguration,
                                      interiorConfiguration, substepScratch);
    const bool substepBitUnchanged = areSecularStatesBitIdentical(convectionFailState, referenceState);

    auto directVelocityFailState = referenceState;
    MantleConvectionWorkspace directWorkspace{};
    const bool directVelocityRejected = !solveMantleConvectionVelocityField(directVelocityFailState, directWorkspace);
    const bool directVelocityBitUnchanged = areSecularStatesBitIdentical(directVelocityFailState, referenceState);

    auto extremeSkinReference = referenceState;
    extremeSkinReference.configuration.enableMantleConvection = false;
    extremeSkinReference.cells[0U].surfaceTemperatureKelvin = 1.0e100;
    auto extremeSkinFailState = extremeSkinReference;
    const bool extremeSkinRejected =
        !executeSecularThermalSubstep(extremeSkinFailState, tinyStepSeconds, tinyStepSeconds, orbitConfiguration,
                                      interiorConfiguration, substepScratch);
    const bool extremeSkinBitUnchanged = areSecularStatesBitIdentical(extremeSkinFailState, extremeSkinReference);

    // Late tectonic failure (locked lid + NaN edge damage) must pass with tectonics off, and reject inside tectonics
    // while leaving state bit-identical when tectonics is on.
    auto tectonicOverflowReference = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
        .enableMantleConvection = false,
    });
    const bool reachedLockedLid =
        advanceSecularThermalPlanet(tectonicOverflowReference, 10.0e6 * chronology::secondsPerJulianYear) &&
        tectonicOverflowReference.isMagmaOceanLockedUp;
    tectonicOverflowReference.tectonicPlates.edges[0U].damage = std::numeric_limits<double>::quiet_NaN();
    constexpr double lateStepSeconds = 1.0;
    const double lateEndSeconds = tectonicOverflowReference.elapsedSeconds + lateStepSeconds;
    SecularThermalSubstepWorkspace overflowScratch(tectonicOverflowReference.cells.size());
    auto disabledTectonicsControl = tectonicOverflowReference;
    disabledTectonicsControl.configuration.enableTectonicPlates = false;
    const bool disabledTectonicsPassed =
        executeSecularThermalSubstep(disabledTectonicsControl, lateStepSeconds, lateEndSeconds, orbitConfiguration,
                                     interiorConfiguration, overflowScratch);
    auto tectonicOverflowTrial = tectonicOverflowReference;
    const bool tectonicOverflowRejected =
        !executeSecularThermalSubstep(tectonicOverflowTrial, lateStepSeconds, lateEndSeconds, orbitConfiguration,
                                      interiorConfiguration, overflowScratch);
    const bool tectonicOverflowBitUnchanged =
        areSecularStatesBitIdentical(tectonicOverflowTrial, tectonicOverflowReference);

    // Late crust-ledger failure: thermal and tectonic stages pass, crust mass ledger rejects due to injected
    // imbalance, leaving the entire SecularThermalPlanetState bit-identical and permitting a clean retry once restored.
    auto crustRollbackReference = initializeSecularThermalPlanet(
        {.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel, .enableMantleConvection = false});
    const bool crustBaseReached =
        advanceSecularThermalPlanet(crustRollbackReference, 15.0e6 * chronology::secondsPerJulianYear) &&
        crustRollbackReference.isMagmaOceanLockedUp;
    auto crustCorruptedReference = crustRollbackReference;
    crustCorruptedReference.crust.massLedger.currentMantleMassKilograms *= 0.5;
    auto crustRollbackTrial = crustCorruptedReference;
    SecularThermalSubstepWorkspace crustScratch(crustRollbackReference.cells.size());
    const double crustStepEndSeconds = crustRollbackReference.elapsedSeconds + 1.0e5 * chronology::secondsPerJulianYear;
    const bool crustSubstepRejected =
        !executeSecularThermalSubstep(crustRollbackTrial, 1.0e5 * chronology::secondsPerJulianYear, crustStepEndSeconds,
                                      orbitConfiguration, interiorConfiguration, crustScratch);
    const bool crustRollbackBitUnchanged = areSecularStatesBitIdentical(crustRollbackTrial, crustCorruptedReference);
    auto crustCleanRetry = crustRollbackReference;
    const bool crustRetrySucceeded =
        executeSecularThermalSubstep(crustCleanRetry, 1.0e5 * chronology::secondsPerJulianYear, crustStepEndSeconds,
                                     orbitConfiguration, interiorConfiguration, crustScratch);

    // Corrupted empty state.crust.cells, mismatched derived crust HPE sum, and cleared active plate records must all
    // reject atomically without mutating state.
    auto emptyCrustReference = referenceState;
    emptyCrustReference.crust.cells.clear();
    auto emptyCrustTrial = emptyCrustReference;
    const bool emptyCrustRejected =
        !advanceSecularThermalPlanet(emptyCrustTrial, tinyStepSeconds) && !emptyCrustTrial.lastAdvanceSucceeded;
    emptyCrustTrial.lastAdvanceSucceeded = emptyCrustReference.lastAdvanceSucceeded;
    const bool emptyCrustBitUnchanged = areSecularStatesBitIdentical(emptyCrustTrial, emptyCrustReference);

    auto corruptedRadiogenicReference = crustRollbackReference;
    corruptedRadiogenicReference.crust.cells[0U].crustRadiogenicMassPerSquareMeter *= 2.0;
    auto corruptedRadiogenicTrial = corruptedRadiogenicReference;
    const bool corruptedRadiogenicRejected =
        !advanceSecularThermalPlanet(corruptedRadiogenicTrial, crustStepEndSeconds) &&
        !corruptedRadiogenicTrial.lastAdvanceSucceeded;
    corruptedRadiogenicTrial.lastAdvanceSucceeded = corruptedRadiogenicReference.lastAdvanceSucceeded;
    const bool corruptedRadiogenicUnchanged =
        areSecularStatesBitIdentical(corruptedRadiogenicTrial, corruptedRadiogenicReference);

    auto clearedPlatesReference = tectonicOverflowReference;
    clearedPlatesReference.tectonicPlates.plates.clear();
    SecularThermalPlanetState clearedPlatesSample{};
    const bool clearedPlatesRejected =
        clearedPlatesReference.tectonicPlates.activePlateCount > 0U &&
        !sampleSecularThermalPlanetAtTarget(clearedPlatesReference, clearedPlatesReference.elapsedSeconds,
                                            clearedPlatesSample);

    requireSimulationCondition(
        failureCount,
        thermalStagesSucceeded && convectionSubstepRejected && substepBitUnchanged && directVelocityRejected &&
            directVelocityBitUnchanged && extremeSkinRejected && extremeSkinBitUnchanged && reachedLockedLid &&
            lateEndSeconds > tectonicOverflowReference.elapsedSeconds && disabledTectonicsPassed &&
            tectonicOverflowRejected && tectonicOverflowBitUnchanged && crustBaseReached && crustSubstepRejected &&
            crustRollbackBitUnchanged && crustRetrySucceeded && emptyCrustRejected && emptyCrustBitUnchanged &&
            corruptedRadiogenicRejected && corruptedRadiogenicUnchanged && clearedPlatesRejected,
        "Rejected convection, skin-overflow, late tectonic-overflow, late crust-ledger, and corrupted crust/plate "
        "substeps leave SecularThermalPlanetState bit-identical and allow clean retry");

    // 2. Provably trigger both remainder and canonical substep halving and verify bit-identity to clean half-steps.
    const SecularThermalConfiguration coarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    auto halvingBaseState = initializeSecularThermalPlanet(coarseConfiguration);
    const bool reachedConvectiveEra =
        advanceSecularThermalPlanet(halvingBaseState, 3'000.0e6 * chronology::secondsPerJulianYear);
    const double halvingStepYears = 4.0e6;
    const double halvingStepSeconds = halvingStepYears * chronology::secondsPerJulianYear;
    const double targetAfterHalving = halvingBaseState.elapsedSeconds + halvingStepSeconds;
    const double midpointAfterHalving = halvingBaseState.elapsedSeconds + 0.5 * halvingStepSeconds;
    auto coarseInteriorConfiguration = coarseConfiguration.interiorConfiguration;
    coarseInteriorConfiguration.enableRadiogenicDecay = coarseConfiguration.enableRadiogenicHeating;

    bool foundSingleHalvingState = false;
    bool rejectedFullStepUnchanged = false;
    SecularThermalPlanetState cleanOneHalfReference{};
    SecularThermalSubstepWorkspace probeScratch(halvingBaseState.cells.size());
    SecularThermalSubstepWorkspace cleanReferenceScratch(halvingBaseState.cells.size());
    for (int scaleAttempt = 0; scaleAttempt < 24; ++scaleAttempt) {
        for (auto& cell : halvingBaseState.cells) {
            cell.mantleConvectionPotentialPascals *= 2.0;
        }
        auto fullTrial = halvingBaseState;
        if (!executeSecularThermalSubstep(fullTrial, halvingStepSeconds, targetAfterHalving, orbitConfiguration,
                                          coarseInteriorConfiguration, probeScratch)) {
            rejectedFullStepUnchanged = areSecularStatesBitIdentical(fullTrial, halvingBaseState);
            cleanOneHalfReference = halvingBaseState;
            foundSingleHalvingState =
                executeSecularThermalSubstep(cleanOneHalfReference, 0.5 * halvingStepSeconds, midpointAfterHalving,
                                             orbitConfiguration, coarseInteriorConfiguration, cleanReferenceScratch);
            break;
        }
    }

    auto cleanTwoHalvesReference = cleanOneHalfReference;
    const bool cleanSecondHalfSucceeded =
        foundSingleHalvingState &&
        executeSecularThermalSubstep(cleanTwoHalvesReference, 0.5 * halvingStepSeconds, targetAfterHalving,
                                     orbitConfiguration, coarseInteriorConfiguration, cleanReferenceScratch);
    if (cleanSecondHalfSucceeded) {
        summarizeSecularThermalPlanet(cleanOneHalfReference, false);
        summarizeSecularThermalPlanet(cleanTwoHalvesReference, false);
    }

    auto remainderHalvedState = halvingBaseState;
    const bool remainderHalvingSucceeded = advanceSecularThermalPlanet(remainderHalvedState, targetAfterHalving);

    auto canonicalHalvedState = halvingBaseState;
    canonicalHalvedState.configuration.maximumSecularStepYears = halvingStepYears;
    const bool canonicalHalvingSucceeded =
        advanceSecularThermalCanonicalSteps(canonicalHalvedState, targetAfterHalving);

    const bool halvingVerified =
        reachedConvectiveEra && foundSingleHalvingState && rejectedFullStepUnchanged && cleanSecondHalfSucceeded &&
        remainderHalvingSucceeded && canonicalHalvingSucceeded &&
        remainderHalvedState.elapsedSeconds == targetAfterHalving &&
        remainderHalvedState.completedSubstepCount == halvingBaseState.completedSubstepCount + 2U &&
        canonicalHalvedState.elapsedSeconds == midpointAfterHalving &&
        canonicalHalvedState.completedSubstepCount == halvingBaseState.completedSubstepCount + 1U &&
        remainderHalvedState.ledger.energyBalanceWithinTolerance &&
        std::abs(remainderHalvedState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
        areSecularStatesBitIdentical(remainderHalvedState, cleanTwoHalvesReference) &&
        areSecularStatesBitIdentical(canonicalHalvedState, cleanOneHalfReference);
    requireSimulationCondition(
        failureCount, halvingVerified,
        "Triggered canonical and remainder substep halving match clean half-step references bit-identically");

    // 3. Synthetic ledger tests isolating L1 no-cancellation, per-substep spikes, short-step leaks vs sub-ULP rounding,
    // and atomic non-finite rejection.
    const double initialEnergy = std::ldexp(1.0, 103);    // ~1.014e31 J (1 ULP = 2^51 J)
    const double stepRadiogenic = std::ldexp(1.0, 90);    // ~1.238e27 J
    const double l1StepError = 3.0 * std::ldexp(1.0, 71); // 6.985e-10 of 2^103 per step; 2x = 1.397e-9 > 1e-9
    SecularThermalEnergyLedger syntheticLedger{
        .initialTotalEnergyJoules = initialEnergy,
        .currentTotalEnergyJoules = initialEnergy,
    };
    SecularThermalEnergyLedger afterL1First{};
    SecularThermalEnergyLedger afterL1Second{};
    const bool l1PairAccepted =
        tryAdvanceSecularSubstepLedger(syntheticLedger, 2.0 * initialEnergy + l1StepError, initialEnergy + l1StepError,
                                       0.0, initialEnergy, 0.0, 0.0, afterL1First) &&
        tryAdvanceSecularSubstepLedger(afterL1First, initialEnergy, -(initialEnergy + l1StepError), 0.0, 0.0,
                                       initialEnergy, 0.0, afterL1Second);
    const bool isolatedL1GateCaught =
        l1PairAccepted && afterL1Second.energyBalanceResidualJoules == 0.0 &&
        afterL1Second.allSubstepsWithinEnergyTolerance &&
        afterL1Second.maximumSubstepRelativeEnergyResidual <= secularEnergyBalanceRelativeTolerance &&
        afterL1Second.accumulatedAbsoluteSubstepEnergyResidualJoules == 2.0 * l1StepError &&
        afterL1Second.accumulatedAbsoluteRelativeEnergyResidual > secularEnergyBalanceRelativeTolerance &&
        !afterL1Second.energyBalanceWithinTolerance;

    // Isolated step spike (2e-9 of step throughput, ~2e-13 of total energy) caught strictly by the per-substep gate.
    constexpr double spikeError = 2.0e18;
    SecularThermalEnergyLedger spikeLedger{};
    const bool spikeAccepted =
        tryAdvanceSecularSubstepLedger(syntheticLedger, initialEnergy + stepRadiogenic + spikeError,
                                       stepRadiogenic + spikeError, stepRadiogenic, 0.0, 0.0, 0.0, spikeLedger);
    const bool singleStepSpikeCaught =
        spikeAccepted && std::abs(spikeLedger.relativeEnergyBalanceResidual) < 1.0e-12 &&
        spikeLedger.accumulatedAbsoluteRelativeEnergyResidual < 1.0e-12 &&
        spikeLedger.maximumSubstepRelativeEnergyResidual > secularEnergyBalanceRelativeTolerance &&
        !spikeLedger.allSubstepsWithinEnergyTolerance && !spikeLedger.energyBalanceWithinTolerance;

    // Representable short-step leak (2^54 J = 8 ULPs dropped completely) must report -1.0 relative residual and fail,
    // while a sub-ULP step (2^50 J = 0.5 ULP of 2^103) stays within the 2-ULP stored-energy rounding floor.
    const double representableShortSolar = std::ldexp(1.0, 54);
    const double subUnitInLastPlaceShortSolar = std::ldexp(1.0, 50);
    SecularThermalEnergyLedger shortLeakLedger{};
    SecularThermalEnergyLedger subUnitInLastPlaceLedger{};
    const bool shortStepDistinctionValid =
        tryAdvanceSecularSubstepLedger(syntheticLedger, initialEnergy, 0.0, 0.0, representableShortSolar, 0.0, 0.0,
                                       shortLeakLedger) &&
        shortLeakLedger.lastSubstepRelativeEnergyResidual == -1.0 &&
        !shortLeakLedger.allSubstepsWithinEnergyTolerance && !shortLeakLedger.energyBalanceWithinTolerance &&
        tryAdvanceSecularSubstepLedger(syntheticLedger, initialEnergy, 0.0, 0.0, subUnitInLastPlaceShortSolar, 0.0, 0.0,
                                       subUnitInLastPlaceLedger) &&
        subUnitInLastPlaceLedger.allSubstepsWithinEnergyTolerance &&
        subUnitInLastPlaceLedger.energyBalanceWithinTolerance;

    SecularThermalEnergyLedger untouchedOutput = afterL1First;
    const bool nanRejected = !tryAdvanceSecularSubstepLedger(syntheticLedger, std::numeric_limits<double>::quiet_NaN(),
                                                             0.0, 0.0, 0.0, 0.0, 0.0, untouchedOutput);
    const bool outputPreserved = untouchedOutput.currentTotalEnergyJoules == afterL1First.currentTotalEnergyJoules &&
                                 untouchedOutput.accumulatedAbsoluteSubstepEnergyResidualJoules ==
                                     afterL1First.accumulatedAbsoluteSubstepEnergyResidualJoules;
    SecularThermalEnergyLedger corruptedLedger = syntheticLedger;
    finalizeSecularCumulativeLedger(corruptedLedger, std::numeric_limits<double>::quiet_NaN(), false);
    requireSimulationCondition(
        failureCount,
        isolatedL1GateCaught && singleStepSpikeCaught && shortStepDistinctionValid && nanRejected && outputPreserved &&
            !corruptedLedger.energyBalanceWithinTolerance,
        "Ledger gates independently catch sign-cancelling L1 drift, isolated step spikes, representable short-step "
        "leaks vs sub-ULP rounding, and non-finite inputs atomically");

    // 6. Finite over-tolerance ledger rejection in executeSecularThermalSubstep rolls back state bit-identically.
    auto overToleranceReference = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
    });
    overToleranceReference.ledger.initialTotalEnergyJoules += 1.0e26;
    auto overToleranceCandidate = overToleranceReference;
    SecularThermalSubstepWorkspace overToleranceScratch(overToleranceCandidate.cells.size());
    auto overToleranceInterior = overToleranceCandidate.configuration.interiorConfiguration;
    overToleranceInterior.enableRadiogenicDecay = overToleranceCandidate.configuration.enableRadiogenicHeating;
    const bool overToleranceRejected = !executeSecularThermalSubstep(
        overToleranceCandidate, 1.0e10, 1.0e10, orbitConfiguration, overToleranceInterior, overToleranceScratch);
    const bool overToleranceBitIdentical = areSecularStatesBitIdentical(overToleranceCandidate, overToleranceReference);
    requireSimulationCondition(failureCount, overToleranceRejected && overToleranceBitIdentical,
                               "Finite over-tolerance thermal ledger step rejects atomically without mutating state");
    return failureCount;
}

} // namespace derivean::simulation::test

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
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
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

    requireSimulationCondition(
        failureCount,
        thermalStagesSucceeded && convectionSubstepRejected && substepBitUnchanged && directVelocityRejected &&
            directVelocityBitUnchanged && extremeSkinRejected && extremeSkinBitUnchanged,
        "Rejected convection and skin-overflow substeps leave SecularThermalPlanetState bit-identical");

    // 2. Provably trigger both remainder and canonical substep halving and verify bit-identity to clean half-steps.
    const SecularThermalConfiguration coarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    auto halvingBaseState = initializeSecularThermalPlanet(coarseConfiguration);
    const bool reachedConvectiveEra =
        advanceSecularThermalPlanet(halvingBaseState, 200.0e6 * chronology::secondsPerJulianYear);
    const double halvingStepSeconds = 4.0e6 * chronology::secondsPerJulianYear;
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
    canonicalHalvedState.configuration.maximumSecularStepYears = 4.0e6;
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
    return failureCount;
}

} // namespace derivean::simulation::test

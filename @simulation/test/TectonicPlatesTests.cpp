// Cohesive tectonic-plate test owner (269 lines): pairs lithosphere strength/damage unit laws with the full
// 0->4.568 Gyr L=4 tectonic plate evolution, NNR, ablation, and determinism verification.
#include "LocalLockupEdgeRegimesUnitTests.hpp"
#include "LocalLockupTectonicsUnitTests.hpp"
#include "SimulationTestSupport.hpp"
#include "TectonicPlatesMechanicsUnitTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStrength.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <thread>

namespace derivean::simulation::test {
namespace {

void verifyLithosphereStrengthAndDamageUnitLaws(int& failureCount) {
    using namespace tectonicPlates;

    // 1. Sub-minimum lithosphere thickness carries zero mechanical strength.
    const double thinStrength = computeIntegratedLithosphereYieldStrengthPascals(300.0, 1600.0, 2'000.0, 9.80665, 0.0);
    requireSimulationCondition(failureCount, thinStrength == 0.0,
                               "Lithosphere thinner than 5 km has zero integrated yield strength");

    // 2. Typical 60 km oceanic lithosphere at Earth gravity yields in the ~20-120 MPa range (Moresi & Solomatov 1998).
    const double intactStrength =
        computeIntegratedLithosphereYieldStrengthPascals(288.0, 1600.0, 60'000.0, 9.80665, 0.0);
    const double damagedStrength =
        computeIntegratedLithosphereYieldStrengthPascals(288.0, 1600.0, 60'000.0, 9.80665, 1.0);
    const double zeroGravityStrength =
        computeIntegratedLithosphereYieldStrengthPascals(288.0, 1600.0, 60'000.0, 0.0, 0.0);
    requireSimulationCondition(
        failureCount, intactStrength >= 15.0e6 && intactStrength <= 120.0e6,
        "60 km intact lithosphere yield strength lies in Earth brittle-ductile range (15-120 MPa)");
    requireSimulationCondition(
        failureCount, damagedStrength > 0.0 && damagedStrength < 0.35 * intactStrength,
        "Full strain-weakening damage reduces lithosphere yield strength below 35% of intact value");
    requireSimulationCondition(failureCount, zeroGravityStrength < intactStrength,
                               "Zero gravity removes Byerlee overburden strengthening");

    // 3. Exact exponential damage/healing integrator stays bounded in [0, 1] for arbitrary dt and matches steady state.
    const double grownDamage = advanceLithosphereEdgeDamage(0.0, 2.0 * intactStrength, intactStrength, 1600.0,
                                                            10.0e6 * chronology::secondsPerJulianYear);
    const double healedDamage = advanceLithosphereEdgeDamage(0.9, 0.5 * intactStrength, intactStrength, 1600.0,
                                                             100.0e6 * chronology::secondsPerJulianYear);
    const double extremeStepDamage = advanceLithosphereEdgeDamage(0.0, 10.0 * intactStrength, intactStrength, 1600.0,
                                                                  1.0e12 * chronology::secondsPerJulianYear);
    requireSimulationCondition(failureCount, grownDamage > 0.5 && grownDamage <= 1.0,
                               "Overstressed edge grows damage past rupture threshold within 10 Myr");
    requireSimulationCondition(failureCount, healedDamage >= 0.0 && healedDamage < 0.2,
                               "Unstressed damaged edge heals thermally over 100 Myr");
    requireSimulationCondition(failureCount, extremeStepDamage >= 0.0 && extremeStepDamage <= 1.0,
                               "Exponential damage integrator stays strictly in [0, 1] even at extreme time steps");

    // 4. Boundary edge kinematics are strictly symmetric under swapping the two plates/cell orientations.
    const auto unitGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 6'371'000.0);
    const math::Vector3Double firstOmega{1.0e-15, -0.5e-15, 0.25e-15};
    const math::Vector3Double secondOmega{-0.4e-15, 0.8e-15, -0.6e-15};
    const auto forwardKinematics = evaluatePlateBoundaryEdgeKinematics(*unitGrid, 0U, firstOmega, secondOmega);
    const auto reversedKinematics = evaluatePlateBoundaryEdgeKinematics(*unitGrid, 0U, secondOmega, firstOmega);
    requireSimulationCondition(
        failureCount,
        std::abs(forwardKinematics.normalConvergenceMetersPerSecond +
                 reversedKinematics.normalConvergenceMetersPerSecond) <= 1.0e-24 &&
            std::abs(forwardKinematics.tangentialSlipMetersPerSecond -
                     reversedKinematics.tangentialSlipMetersPerSecond) <= 1.0e-24,
        "Swapping plate angular velocities negates normal convergence and preserves tangential slip magnitude");
}

void verifyTectonicPlatesEvolutionAndInvariants(int& failureCount) {
    using namespace secularThermal;
    using namespace tectonicPlates;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * secondsPerYear;

    const SecularThermalConfiguration configuration{.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel};
    bool alternateSeedPassed = false;
    bool zeroGravityPassed = false;
    bool noConvectionPassed = false;
    bool determinismPassed = false;
    std::jthread auxiliaryThread([&] {
        SecularThermalConfiguration alternateSeedConfiguration = configuration;
        alternateSeedConfiguration.impactSeed = 43ULL;
        const auto alternateSeedState =
            evaluateSecularThermalPlanetAtAge(alternateSeedConfiguration, 2'000.0e6 * secondsPerYear);
        const auto& alternatePlates = alternateSeedState.tectonicPlates;
        const double alternateAngularScale =
            alternatePlates.rootMeanSquarePlateSpeedMetersPerSecond / alternateSeedState.grid->planetRadiusMeters;
        alternateSeedPassed = alternateSeedState.lastAdvanceSucceeded && alternatePlates.activePlateCount >= 3U &&
                              alternatePlates.divergentBoundaryLengthMeters > 0.0 &&
                              alternatePlates.convergentBoundaryLengthMeters > 0.0 &&
                              alternatePlates.transformBoundaryLengthMeters > 0.0 &&
                              alternatePlates.netLithosphereRotationRadiansPerSecond <=
                                  1.0e-12 * std::max(1.0e-20, alternateAngularScale);

        SecularThermalConfiguration zeroGravityConfiguration = configuration;
        zeroGravityConfiguration.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel;
        zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
        const auto zeroGravityState =
            evaluateSecularThermalPlanetAtAge(zeroGravityConfiguration, 200.0e6 * secondsPerYear);
        zeroGravityPassed = zeroGravityState.lastAdvanceSucceeded &&
                            zeroGravityState.tectonicPlates.maximumLithosphereStressPascals == 0.0 &&
                            zeroGravityState.tectonicPlates.meanLithosphereDamage == 0.0 &&
                            zeroGravityState.tectonicPlates.rupturedEdgeFraction == 0.0 &&
                            zeroGravityState.tectonicPlates.maximumPlateSpeedMetersPerSecond == 0.0;

        SecularThermalConfiguration noConvectionConfiguration = configuration;
        noConvectionConfiguration.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel;
        noConvectionConfiguration.enableMantleConvection = false;
        const auto noConvectionState =
            evaluateSecularThermalPlanetAtAge(noConvectionConfiguration, 200.0e6 * secondsPerYear);
        noConvectionPassed = noConvectionState.lastAdvanceSucceeded &&
                             noConvectionState.tectonicPlates.activePlateCount <= 1U &&
                             noConvectionState.tectonicPlates.maximumPlateSpeedMetersPerSecond == 0.0;

        const auto replayState = evaluateSecularThermalPlanetAtAge(configuration, 20.0e6 * secondsPerYear);
        const auto secondReplayState = evaluateSecularThermalPlanetAtAge(configuration, 20.0e6 * secondsPerYear);
        bool exactMatch =
            replayState.tectonicPlates.activePlateCount == secondReplayState.tectonicPlates.activePlateCount &&
            replayState.tectonicPlates.plates.size() == secondReplayState.tectonicPlates.plates.size();
        for (std::size_t cellIndex = 0U; exactMatch && cellIndex < replayState.tectonicPlates.cells.size();
             ++cellIndex) {
            exactMatch = replayState.tectonicPlates.cells[cellIndex].plateIdentifier ==
                             secondReplayState.tectonicPlates.cells[cellIndex].plateIdentifier &&
                         replayState.tectonicPlates.cells[cellIndex].plateSpeedMetersPerSecond ==
                             secondReplayState.tectonicPlates.cells[cellIndex].plateSpeedMetersPerSecond;
        }
        determinismPassed = exactMatch;
    });

    auto state = initializeSecularThermalPlanet(configuration);

    // At Year 0 magma ocean: 0 plates, 0 stress, 0 damage.
    requireSimulationCondition(failureCount,
                               state.tectonicPlates.activePlateCount == 0U &&
                                   state.tectonicPlates.maximumLithosphereStressPascals == 0.0,
                               "Year-0 magma ocean has zero tectonic plates and zero lithosphere stress");

    constexpr std::array<double, 10> probeAgesMillionYears{
        0.5, 2.0, 10.0, 15.0, 50.0, 150.0, 500.0, 2000.0, 3500.0, chronology::planetGenerationYears * 1.0e-6};
    bool magmaOceanStayedUnplated = true;
    bool seenMultiPlateOnset = false;
    bool sustainedMultiPlateAfterOnset = true;
    for (const double ageMillionYears : probeAgesMillionYears) {
        const bool stepSucceeded = advanceSecularThermalPlanet(state, ageMillionYears * 1.0e6 * secondsPerYear);
        requireSimulationCondition(failureCount, stepSucceeded, "Secular thermal + tectonic step succeeded");
        const auto& plates = state.tectonicPlates;
        if (ageMillionYears <= 0.5 && (plates.activePlateCount != 0U || plates.maximumLithosphereStressPascals != 0.0 ||
                                       plates.meanLithosphereDamage != 0.0)) {
            magmaOceanStayedUnplated = false;
        }
        if (plates.activePlateCount >= 3U) {
            seenMultiPlateOnset = true;
        } else if (seenMultiPlateOnset) {
            sustainedMultiPlateAfterOnset = false;
        }
        std::printf("[tectonic-plates] age=%6.1f Myr | lockup=%d plates=%2u | v_rms=%5.2f v_max=%5.2f cm/yr | "
                    "stress=%5.1f/%5.1f MPa | dmg=%.2f ruptured=%4.1f%% | D=%5.0f C=%5.0f T=%5.0f km | nnr=%.2e\n",
                    ageMillionYears, state.isMagmaOceanLockedUp ? 1 : 0, plates.activePlateCount,
                    plates.rootMeanSquarePlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
                    plates.maximumPlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear,
                    plates.meanLithosphereStressPascals * 1.0e-6, plates.maximumLithosphereStressPascals * 1.0e-6,
                    plates.meanLithosphereDamage, plates.rupturedEdgeFraction * 100.0,
                    plates.divergentBoundaryLengthMeters * 1.0e-3, plates.convergentBoundaryLengthMeters * 1.0e-3,
                    plates.transformBoundaryLengthMeters * 1.0e-3, plates.netLithosphereRotationRadiansPerSecond);
    }
    requireSimulationCondition(
        failureCount, magmaOceanStayedUnplated && seenMultiPlateOnset && sustainedMultiPlateAfterOnset,
        "Magma ocean stays unplated, solid proto-lid transitions to mobile-lid tectonics, and multi-plate regime "
        "persists without spurious collapse through 4.568 Gyr");

    const auto& finalPlates = state.tectonicPlates;
    const double finalRootMeanSquareCentimetersPerYear =
        finalPlates.rootMeanSquarePlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double finalMaximumCentimetersPerYear =
        finalPlates.maximumPlateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;

    // Physical multi-plate tectonic checks at 4.568 Gyr.
    requireSimulationCondition(failureCount, finalPlates.activePlateCount >= 4U && finalPlates.activePlateCount <= 24U,
                               "4.568 Gyr planet sustains multiple coherent tectonic plates (4-24)");
    requireSimulationCondition(
        failureCount, finalRootMeanSquareCentimetersPerYear >= 0.3 && finalRootMeanSquareCentimetersPerYear <= 15.0,
        "4.568 Gyr RMS plate speed lies in realistic terrestrial range (0.3-15 cm/yr)");
    requireSimulationCondition(failureCount, finalMaximumCentimetersPerYear >= finalRootMeanSquareCentimetersPerYear,
                               "Maximum plate speed bounds RMS plate speed");
    requireSimulationCondition(
        failureCount,
        finalPlates.divergentBoundaryLengthMeters > 0.0 && finalPlates.convergentBoundaryLengthMeters > 0.0 &&
            finalPlates.transformBoundaryLengthMeters > 0.0,
        "All three kinematic boundary types (divergent, convergent, transform) emerge naturally");
    requireSimulationCondition(failureCount,
                               finalPlates.plateTectonicsOnsetAgeYears.has_value() &&
                                   *finalPlates.plateTectonicsOnsetAgeYears >= 1.0e6 &&
                                   *finalPlates.plateTectonicsOnsetAgeYears <= 100.0e6,
                               "Plate tectonics onset age is recorded once solidified lithosphere genuinely fractures "
                               "(1-100 Myr)");

    // Exact rigid-body tangency, total plate area partition, minimum area fraction, and zero-net-rotation (NNR)
    // invariants.
    double maximumNormalVelocityLeak = 0.0;
    double plateAreaSum = 0.0;
    bool allPlatesAboveMinimumArea = true;
    for (const auto& record : finalPlates.plates) {
        plateAreaSum += record.areaSquareMeters;
        if (finalPlates.activePlateCount >= 2U && record.areaFraction < minimumTectonicPlateAreaFraction) {
            allPlatesAboveMinimumArea = false;
        }
    }
    for (std::size_t cellIndex = 0U; cellIndex < state.grid->totalCellCount; ++cellIndex) {
        const auto& cellPlate = finalPlates.cells[cellIndex];
        const double radialProjection = std::abs(
            math::computeDotProduct(cellPlate.plateVelocityMetersPerSecond, state.grid->cellDirections[cellIndex]));
        maximumNormalVelocityLeak = std::max(maximumNormalVelocityLeak, radialProjection);
    }
    const double relativeAreaError =
        std::abs(plateAreaSum - state.grid->totalSurfaceAreaSquareMeters) / state.grid->totalSurfaceAreaSquareMeters;
    const double expectedAngularScale =
        finalPlates.rootMeanSquarePlateSpeedMetersPerSecond / state.grid->planetRadiusMeters;
    requireSimulationCondition(failureCount, relativeAreaError < 1.0e-12,
                               "Plate records partition 100% of planetary surface area");
    requireSimulationCondition(failureCount, allPlatesAboveMinimumArea,
                               "Every surviving tectonic plate exceeds minimumTectonicPlateAreaFraction after "
                               "small-fragment merging");
    requireSimulationCondition(failureCount,
                               maximumNormalVelocityLeak <=
                                   1.0e-15 * std::max(1.0, finalPlates.maximumPlateSpeedMetersPerSecond),
                               "Rigid plate Euler velocities are strictly tangent to the sphere");
    requireSimulationCondition(
        failureCount,
        finalPlates.netLithosphereRotationRadiansPerSecond <= 1.0e-12 * std::max(1.0e-20, expectedAngularScale),
        "No-net-rotation (NNR) spherical torque frame cancels global lithosphere spin to < 1e-12");

    auxiliaryThread.join();
    requireSimulationCondition(failureCount, alternateSeedPassed,
                               "Alternate seed 43 sustains multi-plate tectonics, all boundary types, and exact NNR");
    requireSimulationCondition(failureCount, zeroGravityPassed,
                               "Zero-gravity ablation sustains zero lithosphere stress, zero damage, zero rupture, "
                               "and zero plate velocity");
    requireSimulationCondition(failureCount, noConvectionPassed,
                               "Disabled-convection ablation stays an immobile stagnant lid with zero plate velocity");
    requireSimulationCondition(failureCount, determinismPassed,
                               "Tectonic plate fracture and Euler motion are bit-deterministic");
}

} // namespace

int runTectonicPlatesTests() {
    int failureCount = 0;
    verifyLithosphereStrengthAndDamageUnitLaws(failureCount);
    verifyTectonicPlatesMechanicsAnalyticFixtures(failureCount);
    verifyLocalLockupTectonicFixtures(failureCount);
    verifyLocalLockupEdgeRegimeFixtures(failureCount);
    verifyTectonicPlatesEvolutionAndInvariants(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test

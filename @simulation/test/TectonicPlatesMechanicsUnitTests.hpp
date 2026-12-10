#pragma once

#include "SimulationTestSupport.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"
#include "tectonic-plates/fn/EvaluateLithosphereStressAndDamage.hpp"
#include "tectonic-plates/fn/ProjectPlatesNoNetRotation.hpp"
#include "tectonic-plates/fn/SolveCoupledPlateTorques.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"
#include "tectonic-plates/fn/SymmetricTensor3x3Operations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::test {

inline void verifyTectonicPlatesMechanicsAnalyticFixtures(int& failureCount) {
    using namespace secularThermal;
    using namespace tectonicPlates;

    const auto coarseGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 6'371'000.0);
    const std::size_t cellCount = coarseGrid->totalCellCount;
    const double radiusMeters = coarseGrid->planetRadiusMeters;

    // 1. Scale-normalized 3x3 solver accuracy at 1e44 planetary torque scale + singular matrix zero fallback.
    const SymmetricTensor3x3 planetaryScaleTensor{2.0e44, -0.3e44, 0.2e44, 3.0e44, -0.1e44, 2.5e44};
    const math::Vector3Double expectedSolution{1.2e-15, -0.7e-15, 0.5e-15};
    const math::Vector3Double rightHandSide = multiplySymmetricTensor3x3(planetaryScaleTensor, expectedSolution);
    const math::Vector3Double solvedVector = solveSymmetricPositiveDefinite3x3(planetaryScaleTensor, rightHandSide);
    const double relativeSolveError = math::computeVectorLength(math::subtractVectors(solvedVector, expectedSolution)) /
                                      math::computeVectorLength(expectedSolution);
    const math::Vector3Double singularFallback =
        solveSymmetricPositiveDefinite3x3(SymmetricTensor3x3{1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0});
    requireSimulationCondition(
        failureCount, relativeSolveError < 1.0e-13 && math::computeVectorLength(singularFallback) == 0.0,
        "Scale-normalized 3x3 SPD solver stays exact at 1e44 torque scale and returns zero on singular tensors");

    // 2. Covariant symmetric strain-rate invariance: pure 3D rigid rotation produces ~0 Pa stress (not ~112 MPa),
    // whereas nonzero axisymmetric convergence/stretching produces strong positive membrane stress.
    std::vector<SecularThermalCellState> rigidRotationCells(cellCount);
    const math::Vector3Double rigidAxis{0.4e-15, 0.7e-15, -0.5e-15};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto position = math::scaleVector(coarseGrid->cellDirections[cellIndex], radiusMeters);
        const auto velocity = math::computeCrossProduct(rigidAxis, position);
        rigidRotationCells[cellIndex] = {.mantlePotentialTemperatureKelvin = 1600.0,
                                         .surfaceTemperatureKelvin = 288.0,
                                         .thermalLithosphereThicknessMeters = 60'000.0,
                                         .mantleDynamicViscosityPascalSeconds = 1.0e22,
                                         .mantleHorizontalVelocityMetersPerSecond = velocity,
                                         .mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity),
                                         .mantleUpwellingVelocityMetersPerSecond = 0.0};
    }
    auto rigidPlateState = initializeTectonicPlatePlanetState(*coarseGrid);
    const bool rigidEvaluated =
        evaluateLithosphereStressAndDamage(*coarseGrid, rigidRotationCells, 1600.0, 9.80665, true,
                                           1.0e6 * chronology::secondsPerJulianYear, rigidPlateState);

    auto strainingCells = rigidRotationCells;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = coarseGrid->cellDirections[cellIndex];
        // Pure meridional stretching u = k * P_r(e_y) (zero curl, strong symmetric divergence/convergence).
        const auto velocity =
            math::scaleVector(math::projectOntoTangentPlane(math::Vector3Double{0.0, 1.0, 0.0}, direction), 5.0e-9);
        strainingCells[cellIndex].mantleHorizontalVelocityMetersPerSecond = velocity;
        strainingCells[cellIndex].mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity);
    }
    auto strainingPlateState = initializeTectonicPlatePlanetState(*coarseGrid);
    const bool strainingEvaluated =
        evaluateLithosphereStressAndDamage(*coarseGrid, strainingCells, 1600.0, 9.80665, true,
                                           1.0e6 * chronology::secondsPerJulianYear, strainingPlateState);
    requireSimulationCondition(
        failureCount,
        rigidEvaluated && rigidPlateState.maximumLithosphereStressPascals < 1.0e-6 && strainingEvaluated &&
            strainingPlateState.maximumLithosphereStressPascals > 1.0e7,
        "Covariant symmetric strain tensor yields zero stress under rigid rotation and >10 MPa under stretching");

    // 3. Coupled plate-margin action-reaction: identical rotation forcing recovers omega_1 == omega_2 == omega_0 with
    // zero margin drag, and opposing motion satisfies exact Newton's 3rd law torque cancellation.
    const SymmetricTensor3x3 basalFirst{4.0e44, 0.0, 0.0, 4.0e44, 0.0, 4.0e44};
    const SymmetricTensor3x3 basalSecond{6.0e44, 0.0, 0.0, 6.0e44, 0.0, 6.0e44};
    const SymmetricTensor3x3 marginCoupling{2.5e44, -0.2e44, 0.1e44, 2.5e44, 0.3e44, 2.5e44};
    const std::vector<SymmetricTensor3x3> basalTensors{basalFirst, basalSecond};
    const std::vector<PlatePairMarginCoupling> couplings{{0U, 1U, marginCoupling}};
    const math::Vector3Double commonPole{0.3e-15, -0.5e-15, 0.2e-15};
    const std::vector<math::Vector3Double> commonTorques{multiplySymmetricTensor3x3(basalFirst, commonPole),
                                                         multiplySymmetricTensor3x3(basalSecond, commonPole)};
    std::vector<math::Vector3Double> commonSolved;
    const bool commonSolveSucceeded =
        solveCoupledPlateAngularVelocities(basalTensors, couplings, commonTorques, commonSolved);
    const double commonError = std::max(math::computeVectorLength(math::subtractVectors(commonSolved[0], commonPole)),
                                        math::computeVectorLength(math::subtractVectors(commonSolved[1], commonPole))) /
                               math::computeVectorLength(commonPole);

    const std::vector<math::Vector3Double> opposingTorques{{0.0, 2.0e29, 0.0}, {0.0, -2.0e29, 0.0}};
    std::vector<math::Vector3Double> opposingSolved;
    const bool opposingSolveSucceeded =
        solveCoupledPlateAngularVelocities(basalTensors, couplings, opposingTorques, opposingSolved);
    const auto marginTorqueOnFirst =
        multiplySymmetricTensor3x3(marginCoupling, math::subtractVectors(opposingSolved[0], opposingSolved[1]));
    const auto marginTorqueOnSecond =
        multiplySymmetricTensor3x3(marginCoupling, math::subtractVectors(opposingSolved[1], opposingSolved[0]));
    const auto netMarginTorque = math::addVectors(marginTorqueOnFirst, marginTorqueOnSecond);
    const auto uncoupledFirst = solveSymmetricPositiveDefinite3x3(basalFirst, opposingTorques[0]);
    const SymmetricTensor3x3 illConditionedBlock{1.0e44, 0.0, 0.0, 1.0e44, 0.0, 1.0e25};
    std::vector<math::Vector3Double> illConditionedSolution;
    const bool illConditionedRejected = !solveCoupledPlateAngularVelocities(
        std::vector<SymmetricTensor3x3>{illConditionedBlock, illConditionedBlock}, {},
        std::vector<math::Vector3Double>{{0.0, 0.0, 1.0e10}, {0.0, 0.0, -1.0e10}}, illConditionedSolution);
    const SymmetricTensor3x3 nanBlock{std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0, 1.0, 0.0, 1.0};
    const bool nanTensorZeroTorqueRejected = !solveCoupledPlateAngularVelocities(
        std::vector<SymmetricTensor3x3>{nanBlock, basalSecond}, {},
        std::vector<math::Vector3Double>{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}, illConditionedSolution);
    std::vector<math::Vector3Double> tinyTorqueSolution;
    const bool tinyTorqueSolved = solveCoupledPlateAngularVelocities(
        std::vector<SymmetricTensor3x3>{{1.0, 0.0, 0.0, 1.0, 0.0, 1.0}, {1.0, 0.0, 0.0, 1.0, 0.0, 1.0}}, {},
        std::vector<math::Vector3Double>{{1.0e-200, 0.0, 0.0}, {0.0, 0.0, 0.0}}, tinyTorqueSolution);
    requireSimulationCondition(
        failureCount,
        commonSolveSucceeded && commonError < 1.0e-13 && opposingSolveSucceeded && illConditionedRejected &&
            nanTensorZeroTorqueRejected && tinyTorqueSolved &&
            std::abs(tinyTorqueSolution[0].coordinateX - 1.0e-200) <= 1.0e-213 &&
            math::computeVectorLength(netMarginTorque) <= 1.0e-14 * math::computeVectorLength(marginTorqueOnFirst) &&
            math::computeVectorLength(opposingSolved[0]) < math::computeVectorLength(uncoupledFirst),
        "Coupled margin solver exerts zero drag on common rotation, obeys exact action-reaction, handles tiny "
        "torques, and rejects NaN or unconverged ill-conditioned blocks");

    // 4. Sign-consistent isostatic ridge-push on warm flanks: even when all cells are warmer than T_mean, a thin hot
    // northern ridge (20 km) pushes plates strictly southward toward thicker cooler southern lithosphere (80 km).
    std::vector<SecularThermalCellState> ridgeCells(cellCount);
    auto ridgePlateState = initializeTectonicPlatePlanetState(*coarseGrid);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeWeight = 0.5 * (1.0 - coarseGrid->cellDirections[cellIndex].coordinateY);
        ridgeCells[cellIndex] = {.mantlePotentialTemperatureKelvin = 1650.0 + 120.0 * (1.0 - 0.4 * latitudeWeight),
                                 .surfaceTemperatureKelvin = 288.0,
                                 .thermalLithosphereThicknessMeters = 20'000.0 + 60'000.0 * latitudeWeight,
                                 .mantleDynamicViscosityPascalSeconds = 1.0e21};
        // Two longitudinal hemispheres (east +X vs west -X) so meridional ridge push drives each plate southward.
        ridgePlateState.cells[cellIndex].plateIdentifier =
            coarseGrid->cellDirections[cellIndex].coordinateX >= 0.0 ? 1U : 2U;
    }
    const bool ridgeSolved = solvePlateEulerMotionAndBoundaries(*coarseGrid, ridgeCells, 9.80665, ridgePlateState);
    // East plate (+X) moving southward corresponds to omega_z < 0 (v = omega x (+R,0,0) = (0, +R*omega_z, 0) < 0).
    // Check average southward velocity (v_y < 0) on equatorial cells of both hemispheres.
    double equatorialVerticalVelocitySum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(coarseGrid->cellDirections[cellIndex].coordinateY) < 0.35) {
            equatorialVerticalVelocitySum += ridgePlateState.cells[cellIndex].plateVelocityMetersPerSecond.coordinateY;
        }
    }
    requireSimulationCondition(failureCount, ridgeSolved && equatorialVerticalVelocitySum < 0.0,
                               "Isostatic ridge-push drives plates downhill from thin hot ridges toward thicker cooler "
                               "flanks even above T_mean");

    // 5. Equal Euler poles classify as Stationary (never inflating transform length), and post-NNR speed cap preserves
    // NNR.
    auto stationaryState = initializeTectonicPlatePlanetState(*coarseGrid);
    stationaryState.plates = {
        {.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 1.0e-15, 0.0}},
        {.plateIdentifier = 2U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 1.0e-15, 0.0}},
    };
    std::unordered_map<std::uint32_t, std::size_t> twoPlateSlots{{1U, 0U}, {2U, 1U}};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        stationaryState.cells[cellIndex].plateIdentifier =
            coarseGrid->cellDirections[cellIndex].coordinateY >= 0.0 ? 1U : 2U;
    }
    classifyTectonicPlateBoundaries(*coarseGrid, twoPlateSlots, stationaryState);
    bool sawStationaryEdge = false;
    for (const auto& edgeState : stationaryState.edges) {
        if (edgeState.boundaryKind == PlateBoundaryKind::Stationary) {
            sawStationaryEdge = true;
            break;
        }
    }

    // Asymmetric 10/90 plate cap check: extreme opposing poles after NNR must still stay <= cap with NNR < 1e-12.
    auto cappedState = initializeTectonicPlatePlanetState(*coarseGrid);
    cappedState.plates = {
        {.plateIdentifier = 1U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 1.0e-12, 0.0}},
        {.plateIdentifier = 2U, .eulerPoleAngularVelocityRadiansPerSecond = {0.0, -1.0e-12, 0.0}},
    };
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        cappedState.cells[cellIndex].plateIdentifier =
            coarseGrid->cellDirections[cellIndex].coordinateY >= 0.78 ? 1U : 2U;
    }
    projectPlatesOntoNoNetRotationFrame(*coarseGrid, twoPlateSlots, cappedState);
    const double cappedAngularScale = cappedState.rootMeanSquarePlateSpeedMetersPerSecond / radiusMeters;
    requireSimulationCondition(
        failureCount,
        sawStationaryEdge && stationaryState.transformBoundaryLengthMeters == 0.0 &&
            cappedState.maximumPlateSpeedMetersPerSecond <= maximumPlateSurfaceSpeedMetersPerSecond * (1.0 + 1.0e-12) &&
            cappedState.netLithosphereRotationRadiansPerSecond <= 1.0e-12 * std::max(1.0e-20, cappedAngularScale),
        "Equal poles classify as Stationary (zero transform length) and post-NNR speed cap preserves exact NNR");

    // 6. Explicit enableTectonicPlates = false ablation keeps zero plates and zero stress.
    SecularThermalConfiguration disabledTectonicsConfiguration{
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel, .enableTectonicPlates = false};
    const auto disabledState =
        evaluateSecularThermalPlanetAtAge(disabledTectonicsConfiguration, 50.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(
        failureCount,
        disabledState.lastAdvanceSucceeded && disabledState.tectonicPlates.activePlateCount == 0U &&
            disabledState.tectonicPlates.maximumLithosphereStressPascals == 0.0,
        "enableTectonicPlates=false ablation keeps zero active plates and zero lithosphere stress");
}

} // namespace derivean::simulation::test

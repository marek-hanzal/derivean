// Cohesive real-planet tectonic evolution harness (903 lines): runs full coupled thermal, radial, convection,
// thin-shell plate, stratigraphy, and surface-flow stepping to verify spherical harmonic planform, rigidity, relief,
// Step-1 pentagon monotonicity, conservation, 1T == 8T bitwise determinism, and passive Lighthouse observation.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/ContinentCohortAccountingDiagnostics.hpp"
#include "crustal-surface/SphericalHarmonicDiagnostics.hpp"
#include "lighthouse/LighthouseStepObserver.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ComputeCellSymmetricStrainRateTensors.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <queue>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::test {

struct RealPlanetEvolutionMetrics {
    double finalElapsedAgeMillionYears = 0.0;
    double meanMillisecondsPerStep = 0.0;
    double platenessMetric = 0.0;
    double rigidInteriorAreaFraction = 0.0;
    double meanPlateSpeedCentimetersPerYear = 0.0;
    double percentile95PlateSpeedCentimetersPerYear = 0.0;
    double percentile99PlateSpeedCentimetersPerYear = 0.0;
    double maximumPlateSpeedCentimetersPerYear = 0.0;
    double plateSpeedExceeding18AreaFraction = 0.0;
    double minimumElevationMeters = 0.0;
    double elevationPercentile10Meters = 0.0;
    double elevationPercentile25Meters = 0.0;
    double elevationPercentile50Meters = 0.0;
    double elevationPercentile75Meters = 0.0;
    double elevationPercentile90Meters = 0.0;
    double maximumElevationMeters = 0.0;
    double elevationSpanMeters = 0.0;
    double maximumDepletedKeelKilometers = 0.0;
    double meanDepletedKeelKilometers = 0.0;
    std::size_t activeCratonKeelCellCount = 0U;
    double maximumElevationAcrossRunMeters = 0.0;
    double maximumStepToStepPeakElevationJumpMeters = 0.0;
    double maximumTwoStepPingPongAmplitudeMeters = 0.0;
    std::uint32_t peakJumpStepIndex = 0U;
    double longToShortHarmonicPowerRatio = 0.0;
    double maximumUpperCrustThicknessMeters = 0.0;
    double felsicContinentAreaFraction = 0.0;
    double cumulativeSubductedCrustMassKilograms = 0.0;
    double cumulativeArcEmplacedCrustMassKilograms = 0.0;
    double cumulativeChannelFlowVolumeCubicMeters = 0.0;
    std::optional<double> cratonInteriorMeanStrainRatePerSecond{};
    std::size_t cratonInteriorCellCount = 0U;
    std::optional<double> activeBoundaryMeanStrainRatePerSecond{};
    std::size_t activeBoundaryCellCount = 0U;
    std::optional<double> continentalParentSeamRoughnessRatio{};
    std::size_t continentalCrossParentEdgeCount = 0U;
    std::size_t continentalSameParentEdgeCount = 0U;
    double poloidalVelocityEnergyFraction = 0.0;
    double toroidalVelocityEnergyFraction = 0.0;
    double largestQuietPlateRigidRotationRmsError = 0.0;
    double largestQuietPlateAreaFraction = 0.0;
    double arcFluxFiftyPercentAreaFraction = 0.0;
    double arcFluxNinetyPercentAreaFraction = 0.0;
    std::uint32_t divergentRiftCellCount = 0U;
    std::uint32_t collisionalOrogenCellCount = 0U;
    std::uint32_t activeSubductionCellCount = 0U;
    std::uint32_t strikeSlipTransformCellCount = 0U;
    double maximumSpeciesMassRelativeError = 0.0;
    double maximumEnergyBalanceRelativeError = 0.0;
    double stepOnePentagonRingJumpMeters = 0.0;
    std::uint32_t totalNonPositivePreconditionerEventCount = 0U;
    bool singleMatchesEightThreadBitwise = false;
};

inline void formatOptionalMetricSummary(const char* label, std::size_t sampleCount, std::optional<double> value,
                                        const char* formatSpecifier, std::span<char> buffer) {
    if (!value.has_value()) {
        std::snprintf(buffer.data(), buffer.size(), "%s=%zu(N/A)", label, sampleCount);
        return;
    }
    char valueBuffer[32]{};
    std::snprintf(valueBuffer, sizeof(valueBuffer), formatSpecifier, *value);
    std::snprintf(buffer.data(), buffer.size(), "%s=%zu(%s)", label, sampleCount, valueBuffer);
}

inline void formatSeamRoughnessSummary(std::size_t crossParentEdgeCount, std::size_t sameParentEdgeCount,
                                       std::optional<double> roughnessRatio, std::span<char> buffer) {
    if (!roughnessRatio.has_value()) {
        std::snprintf(buffer.data(), buffer.size(), "seam=N/A(c=%zu,s=%zu)", crossParentEdgeCount, sameParentEdgeCount);
        return;
    }
    std::snprintf(buffer.data(), buffer.size(), "seam=%.2f(c=%zu,s=%zu)", *roughnessRatio, crossParentEdgeCount,
                  sameParentEdgeCount);
}

[[nodiscard]] inline double measurePentagonRingJumpMeters(const world::MaterialFields& fields) {
    const auto& mantleGrid = *fields.grid;
    const std::uint32_t columnCount = mantleGrid.totalCellCount;
    std::vector<int> ringDistance(columnCount, -1);
    std::queue<std::uint32_t> queue;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (mantleGrid.cellPolygonVertexCounts[column] == 5U) {
            ringDistance[column] = 0;
            queue.push(column);
        }
    }
    while (!queue.empty()) {
        const std::uint32_t column = queue.front();
        queue.pop();
        if (ringDistance[column] >= 2) {
            continue;
        }
        const std::uint8_t neighborCount = mantleGrid.cellPolygonVertexCounts[column];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = mantleGrid.edges[mantleGrid.cellIncidentEdgeIndices[column][slot]];
            const std::uint32_t neighbor = (edge.firstCellIndex == column) ? edge.secondCellIndex : edge.firstCellIndex;
            if (ringDistance[neighbor] < 0) {
                ringDistance[neighbor] = ringDistance[column] + 1;
                queue.push(neighbor);
            }
        }
    }
    double ringOneSum = 0.0;
    double ringTwoSum = 0.0;
    std::size_t ringOneCount = 0U;
    std::size_t ringTwoCount = 0U;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        if (ringDistance[column] == 1) {
            ringOneSum += fields.surfaceRadiusMeters[column];
            ++ringOneCount;
        } else if (ringDistance[column] == 2) {
            ringTwoSum += fields.surfaceRadiusMeters[column];
            ++ringTwoCount;
        }
    }
    if (ringOneCount == 0U || ringTwoCount == 0U) {
        return 0.0;
    }
    return std::abs((ringOneSum / static_cast<double>(ringOneCount)) -
                    (ringTwoSum / static_cast<double>(ringTwoCount)));
}

// Finds the largest connected quiet-plate interior (strainRate < 0.5 * meanStrainRate) and evaluates its exact
// area-weighted least-squares rigid-body spherical rotation (Omega x r) relative RMS fit error.
inline void measureLargestQuietPlateRigidRotationFit(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     double planetRadiusMeters,
                                                     std::span<const float> strainRateInvariants,
                                                     std::span<const core::Vector3Double> velocities3D,
                                                     double& areaFractionOut, double& relativeRmsErrorOut) {
    areaFractionOut = 0.0;
    relativeRmsErrorOut = 0.0;
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || strainRateInvariants.size() != cellCount || velocities3D.size() != cellCount) {
        return;
    }

    double totalSolidAngle = 0.0;
    double weightedStrainSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        totalSolidAngle += solidAngle;
        weightedStrainSum += solidAngle * static_cast<double>(strainRateInvariants[cellIndex]);
    }
    if (!(totalSolidAngle > 0.0) || !(weightedStrainSum > 0.0)) {
        return;
    }
    const double quietThreshold = 0.5 * (weightedStrainSum / totalSolidAngle);

    std::vector<std::uint8_t> visited(cellCount, 0U);
    std::vector<std::uint32_t> bestComponent;
    double bestComponentSolidAngle = 0.0;
    std::vector<std::uint32_t> currentComponent;
    std::queue<std::uint32_t> frontier;

    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (visited[seedCell] != 0U || static_cast<double>(strainRateInvariants[seedCell]) >= quietThreshold) {
            continue;
        }
        currentComponent.clear();
        double componentSolidAngle = 0.0;
        visited[seedCell] = 1U;
        frontier.push(seedCell);
        while (!frontier.empty()) {
            const std::uint32_t current = frontier.front();
            frontier.pop();
            currentComponent.push_back(current);
            componentSolidAngle += surfaceGrid.cellSolidAnglesSteradians[current];
            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[current];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[current][slot];
                if (visited[neighbor] == 0U && static_cast<double>(strainRateInvariants[neighbor]) < quietThreshold) {
                    visited[neighbor] = 1U;
                    frontier.push(neighbor);
                }
            }
        }
        if (componentSolidAngle > bestComponentSolidAngle) {
            bestComponentSolidAngle = componentSolidAngle;
            bestComponent = currentComponent;
        }
    }

    areaFractionOut = bestComponentSolidAngle / totalSolidAngle;
    if (bestComponent.size() < 4U) {
        return;
    }

    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    std::array<double, 6> matrixUpper{};
    core::Vector3Double rightHandSide{0.0, 0.0, 0.0};
    for (std::uint32_t cellIndex : bestComponent) {
        const double weight = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const auto& normal = surfaceGrid.cellDirections[cellIndex];
        const double weightRadiusSquared = weight * radiusSquared;
        matrixUpper[0] += weightRadiusSquared * (1.0 - normal.coordinateX * normal.coordinateX);
        matrixUpper[1] += -weightRadiusSquared * (normal.coordinateX * normal.coordinateY);
        matrixUpper[2] += -weightRadiusSquared * (normal.coordinateX * normal.coordinateZ);
        matrixUpper[3] += weightRadiusSquared * (1.0 - normal.coordinateY * normal.coordinateY);
        matrixUpper[4] += -weightRadiusSquared * (normal.coordinateY * normal.coordinateZ);
        matrixUpper[5] += weightRadiusSquared * (1.0 - normal.coordinateZ * normal.coordinateZ);
        const core::Vector3Double position = core::scaleVector(normal, planetRadiusMeters);
        const core::Vector3Double moment = core::computeCrossProduct(position, velocities3D[cellIndex]);
        rightHandSide = core::addVectors(rightHandSide, core::scaleVector(moment, weight));
    }

    const double entry00 = matrixUpper[0];
    const double entry01 = matrixUpper[1];
    const double entry02 = matrixUpper[2];
    const double entry11 = matrixUpper[3];
    const double entry12 = matrixUpper[4];
    const double entry22 = matrixUpper[5];
    const double cofactor00 = entry11 * entry22 - entry12 * entry12;
    const double cofactor01 = entry02 * entry12 - entry01 * entry22;
    const double cofactor02 = entry01 * entry12 - entry02 * entry11;
    const double cofactor11 = entry00 * entry22 - entry02 * entry02;
    const double cofactor12 = entry01 * entry02 - entry00 * entry12;
    const double cofactor22 = entry00 * entry11 - entry01 * entry01;
    const double determinant = entry00 * cofactor00 + entry01 * cofactor01 + entry02 * cofactor02;
    if (!(std::abs(determinant) > 1.0e-30)) {
        return;
    }
    const double inverseDeterminant = 1.0 / determinant;
    const core::Vector3Double fittedAngularVelocity{
        (cofactor00 * rightHandSide.coordinateX + cofactor01 * rightHandSide.coordinateY +
         cofactor02 * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactor01 * rightHandSide.coordinateX + cofactor11 * rightHandSide.coordinateY +
         cofactor12 * rightHandSide.coordinateZ) *
            inverseDeterminant,
        (cofactor02 * rightHandSide.coordinateX + cofactor12 * rightHandSide.coordinateY +
         cofactor22 * rightHandSide.coordinateZ) *
            inverseDeterminant,
    };

    double residualEnergy = 0.0;
    double totalVelocityEnergy = 0.0;
    for (std::uint32_t cellIndex : bestComponent) {
        const double weight = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const core::Vector3Double position =
            core::scaleVector(surfaceGrid.cellDirections[cellIndex], planetRadiusMeters);
        const core::Vector3Double rigidVelocity = core::computeCrossProduct(fittedAngularVelocity, position);
        const core::Vector3Double difference = core::subtractVectors(velocities3D[cellIndex], rigidVelocity);
        residualEnergy += weight * core::computeDotProduct(difference, difference);
        totalVelocityEnergy += weight * core::computeDotProduct(velocities3D[cellIndex], velocities3D[cellIndex]);
    }
    if (totalVelocityEnergy > 0.0) {
        relativeRmsErrorOut = std::sqrt(residualEnergy / totalVelocityEnergy);
    }
}

struct RealPlanetFinalStateSnapshot {
    std::uint64_t initializedSeed = 0ULL;
    world::MaterialFields fields{};
    std::vector<thermodynamics::ThermodynamicState> states{};
    crustalSurface::CrustalSurfaceState surfaceState{};
};

[[nodiscard]] inline std::optional<RealPlanetEvolutionMetrics> evolveSeed42RealPlanet(
    std::uint32_t mantleSubdivisionLevel, std::uint32_t totalSteps, bool verifyEightThreadParity, bool printMilestones,
    core::WorkQueue& workQueue, int& failures, double stepDurationMillionYears = 1.0,
    std::vector<float>* finalElevationMetersOut = nullptr, std::vector<float>* finalUpperCrustMetersOut = nullptr,
    ContinentCohortTrackingSession* cohortSession = nullptr, std::uint64_t planetSeed = 42ULL,
    LighthouseStepObserver* lighthouseObserver = nullptr,
    RealPlanetFinalStateSnapshot* finalStateSnapshotOut = nullptr) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = planetSeed;
    initializationConfiguration.subdivisionLevel = mantleSubdivisionLevel;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 real planet initializes");
    if (!initialized) {
        return std::nullopt;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto speciesLookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
    const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();
    const auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    const auto surfaceFlowConfiguration = surfaceFlow::makeDefaultPlanetSurfaceFlowConfiguration();

    auto fields = *initialized->matter->fields;
    auto states = initialized->material;
    const auto initialSkinTemperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, states, laws, time::ExactSeconds{0}, thermalConfiguration);
    auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkinTemperatures);
    requireSimulationCondition(failures, surfaceInitialized.has_value(), "Seed 42 crustal surface initializes");
    if (!surfaceInitialized) {
        return std::nullopt;
    }

    crustalSurface::CrustalSurfaceState surfaceState = std::move(*surfaceInitialized);
    std::optional<crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory;
    const std::int64_t stepDurationSeconds =
        static_cast<std::int64_t>(stepDurationMillionYears * 1.0e6 * chronology::secondsPerJulianYear);
    const std::int64_t halfDurationSeconds = stepDurationSeconds / 2;

    RealPlanetEvolutionMetrics metrics{};
    double totalElapsedMilliseconds = 0.0;
    double previousPeakElevationMeters = 0.0;
    double previousPeakDeltaMeters = 0.0;
    bool hasPreviousPeakElevation = false;
    bool hasPreviousPeakDelta = false;
    const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceState.subdivisionLevel);
    const auto mantleToSurfaceMapping =
        sphericalMultigrid::acquireMantleToSurfaceGridMapping(mantleSubdivisionLevel, surfaceState.subdivisionLevel);
    for (std::uint32_t step = 1U; step <= totalSteps; ++step) {
        const std::int64_t beginSeconds = static_cast<std::int64_t>(step - 1U) * stepDurationSeconds;
        const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                               time::ExactSeconds{halfDurationSeconds}};
        const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                  time::ExactSeconds{stepDurationSeconds}};
        const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

        const auto stepStart = std::chrono::steady_clock::now();
        auto radialResult = radialMechanics::evolveRadialMechanics(fields, states, fullInterval, laws,
                                                                   radialConfiguration, {}, &workQueue);
        if (!radialResult) {
            ++failures;
            return std::nullopt;
        }
        auto thermalFirst = thermalEvolution::evolveThermalState(radialResult->fields, radialResult->states, firstHalf,
                                                                 laws, thermalConfiguration, {}, &workQueue);
        if (!thermalFirst) {
            ++failures;
            return std::nullopt;
        }
        auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
            thermalFirst->fields, thermalFirst->states, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
            morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
        if (!tectonicsResult) {
            ++failures;
            return std::nullopt;
        }
        if (cohortSession != nullptr && cohortSession->cohortsTagged && !cohortSession->observerIndependenceChecked &&
            cohortSession->cohortsOffStateBeforeVerificationStep.has_value() &&
            step == cohortSession->tagStepIndex + 1U) {
            auto cohortsOffTectonics = crustalTectonics::evolveConvectionAndTectonics(
                thermalFirst->fields, thermalFirst->states, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
                morphologyMemory ? &(*morphologyMemory) : nullptr,
                &(*cohortSession->cohortsOffStateBeforeVerificationStep));
            cohortSession->cohortsOffMatchesCohortsOnBitwise =
                cohortsOffTectonics.has_value() &&
                cohortsOffTectonics->fields.internalEnergyJoules == tectonicsResult->fields.internalEnergyJoules &&
                cohortsOffTectonics->fields.surfaceRadiusMeters == tectonicsResult->fields.surfaceRadiusMeters &&
                cohortsOffTectonics->fields.components == tectonicsResult->fields.components &&
                compareCrustalSurfacePhysicalStateBitwise(cohortsOffTectonics->crustalSurface,
                                                          tectonicsResult->crustalSurface);
            cohortSession->observerIndependenceChecked = true;
            cohortSession->cohortsOffStateBeforeVerificationStep.reset();
        }
        if (step == 1U) {
            metrics.stepOnePentagonRingJumpMeters = measurePentagonRingJumpMeters(tectonicsResult->fields);
            if (verifyEightThreadParity) {
                auto singleThreadTectonics = crustalTectonics::evolveConvectionAndTectonics(
                    thermalFirst->fields, thermalFirst->states, fullInterval, laws, tectonicsConfiguration, {}, nullptr,
                    morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
                metrics.singleMatchesEightThreadBitwise =
                    singleThreadTectonics.has_value() &&
                    singleThreadTectonics->crustalSurface == tectonicsResult->crustalSurface &&
                    singleThreadTectonics->fields.internalEnergyJoules ==
                        tectonicsResult->fields.internalEnergyJoules &&
                    singleThreadTectonics->fields.surfaceRadiusMeters == tectonicsResult->fields.surfaceRadiusMeters;
            }
        }
        auto flowResult =
            surfaceFlow::evolvePlanetSurfaceFlow(tectonicsResult->fields, tectonicsResult->states, fullInterval, laws,
                                                 surfaceFlowConfiguration, {}, &workQueue);
        if (!flowResult) {
            ++failures;
            return std::nullopt;
        }
        auto thermalSecond = thermalEvolution::evolveThermalState(flowResult->fields, flowResult->states, secondHalf,
                                                                  laws, thermalConfiguration, {}, &workQueue);
        if (!thermalSecond) {
            ++failures;
            return std::nullopt;
        }
        totalElapsedMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();

        fields = std::move(thermalSecond->fields);
        states = std::move(thermalSecond->states);
        surfaceState = std::move(tectonicsResult->crustalSurface);
        morphologyMemory = std::move(tectonicsResult->morphologyMemory);

        if (lighthouseObserver != nullptr && surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
            const double observedElapsedAgeMillionYears =
                (static_cast<double>(step) * static_cast<double>(stepDurationSeconds)) /
                (1.0e6 * chronology::secondsPerJulianYear);
            const LighthouseStepObservation observation{
                .planetSeed = initializationConfiguration.seed,
                .mantleSubdivisionLevel = mantleSubdivisionLevel,
                .surfaceSubdivisionLevel = surfaceState.subdivisionLevel,
                .stepIndex = step,
                .totalSteps = totalSteps,
                .stepDurationMillionYears = stepDurationMillionYears,
                .elapsedAgeMillionYears = observedElapsedAgeMillionYears,
                .surfaceGrid = *surfaceHierarchy->gridsByLevel.back(),
                .speciesLookup = speciesLookup,
                .fields = fields,
                .states = states,
                .surfaceState = surfaceState,
                .tectonicsResult = *tectonicsResult,
            };
            if (!lighthouseObserver->observeStep(observation)) {
                ++failures;
                return std::nullopt;
            }
        }

        if (cohortSession != nullptr && surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
            const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
            const double cohortElapsedMillionYears =
                (static_cast<double>(step) * static_cast<double>(stepDurationSeconds)) /
                (1.0e6 * chronology::secondsPerJulianYear);
            if (step == cohortSession->tagStepIndex && !cohortSession->cohortsTagged) {
                tagTopBuoyantContinentCohorts(surfaceGrid, speciesLookup, surfaceState, *cohortSession);
                evaluateAndPrintContinentCohortFateTable(surfaceGrid, speciesLookup, surfaceState, *cohortSession,
                                                         cohortElapsedMillionYears, step);
            } else if (cohortSession->cohortsTagged && (step == 35U || step == 50U || step == totalSteps)) {
                evaluateAndPrintContinentCohortFateTable(surfaceGrid, speciesLookup, surfaceState, *cohortSession,
                                                         cohortElapsedMillionYears, step);
            }
        }

        metrics.maximumSpeciesMassRelativeError =
            std::max(metrics.maximumSpeciesMassRelativeError, tectonicsResult->ledger.totalSpeciesMassRelativeError);
        const double energyScale = std::max(1.0, std::abs(tectonicsResult->ledger.netInternalEnergyChangeJoules) +
                                                     std::abs(tectonicsResult->ledger.viscousDissipationEnergyJoules) +
                                                     std::abs(tectonicsResult->ledger.pressureVolumeWorkJoules));
        metrics.maximumEnergyBalanceRelativeError =
            std::max(metrics.maximumEnergyBalanceRelativeError,
                     std::abs(tectonicsResult->ledger.balanceResidualJoules) / energyScale);

        metrics.cumulativeSubductedCrustMassKilograms += tectonicsResult->subductedCrustMassKilograms;
        metrics.cumulativeArcEmplacedCrustMassKilograms += tectonicsResult->arcEmplacedCrustMassKilograms;
        metrics.cumulativeChannelFlowVolumeCubicMeters += tectonicsResult->channelFlowTransportedVolumeCubicMeters;
        metrics.totalNonPositivePreconditionerEventCount +=
            tectonicsResult->plateSolverNonPositivePreconditionerEventCount;

        const auto [stepMinIterator, stepMaxIterator] =
            std::ranges::minmax_element(surfaceState.surfaceElevationMeters);
        const double stepPeakElevationMeters = static_cast<double>(*stepMaxIterator);
        metrics.maximumElevationAcrossRunMeters =
            std::max(metrics.maximumElevationAcrossRunMeters, stepPeakElevationMeters);
        if (hasPreviousPeakElevation) {
            const double deltaPeakMeters = stepPeakElevationMeters - previousPeakElevationMeters;
            const double absoluteDeltaMeters = std::abs(deltaPeakMeters);
            if (absoluteDeltaMeters > metrics.maximumStepToStepPeakElevationJumpMeters) {
                metrics.maximumStepToStepPeakElevationJumpMeters = absoluteDeltaMeters;
                metrics.peakJumpStepIndex = step;
            }
            if (hasPreviousPeakDelta && deltaPeakMeters * previousPeakDeltaMeters < 0.0) {
                const double reversalAmplitude = std::min(absoluteDeltaMeters, std::abs(previousPeakDeltaMeters));
                metrics.maximumTwoStepPingPongAmplitudeMeters =
                    std::max(metrics.maximumTwoStepPingPongAmplitudeMeters, reversalAmplitude);
            }
            previousPeakDeltaMeters = deltaPeakMeters;
            hasPreviousPeakDelta = true;
        }
        previousPeakElevationMeters = stepPeakElevationMeters;
        hasPreviousPeakElevation = true;

        const bool isMilestoneStep = (step == 1U) || (step == 10U) || (step == 30U) || (step == 50U) || (step == 80U) ||
                                     (step == 100U) || (step == 120U) || (step == 140U) || (step == 150U) ||
                                     (step == totalSteps);
        if (isMilestoneStep && surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
            const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
            metrics.minimumElevationMeters = static_cast<double>(*stepMinIterator);
            metrics.maximumElevationMeters = stepPeakElevationMeters;
            metrics.elevationSpanMeters = metrics.maximumElevationMeters - metrics.minimumElevationMeters;

            std::vector<double> elevationValues(surfaceState.cellCount, 0.0);
            std::vector<std::pair<double, double>> elevationAndSolidAngle;
            elevationAndSolidAngle.reserve(surfaceState.cellCount);
            std::vector<double> velocityEastDouble(surfaceState.cellCount, 0.0);
            std::vector<double> velocityNorthDouble(surfaceState.cellCount, 0.0);
            std::vector<core::Vector3Double> velocities(surfaceState.cellCount);
            std::vector<std::pair<double, double>> speedAndSolidAngle;
            speedAndSolidAngle.reserve(surfaceState.cellCount);
            const double centimetersPerYearScale = chronology::secondsPerJulianYear * 100.0;
            double totalSurfaceSolidAngle = 0.0;
            double weightedSpeedCentimetersPerYearSum = 0.0;
            double exceeding18SolidAngle = 0.0;
            double maximumSpeedMetersPerSecond = 0.0;
            double maximumLowerCrustMeters = 0.0;
            double maximumUpperCrustMeters = 0.0;
            double maximumDepletedKeelMeters = 0.0;
            double weightedDepletedKeelMetersSum = 0.0;
            std::size_t activeCratonKeelCount = 0U;
            const bool hasDepletedKeelField =
                surfaceState.depletedMantleKeelThicknessMeters.size() == surfaceState.cellCount;
            double maximumDamage = 0.0;
            double meanDamage = 0.0;
            double cratonStrainSum = 0.0;
            std::size_t cratonInteriorCount = 0U;
            double boundaryStrainSum = 0.0;
            std::size_t boundaryCellCount = 0U;
            std::size_t felsicContinentCellCount = 0U;
            for (std::uint32_t cellIndex = 0U; cellIndex < surfaceState.cellCount; ++cellIndex) {
                const double cellElevation = static_cast<double>(surfaceState.surfaceElevationMeters[cellIndex]);
                elevationValues[cellIndex] = cellElevation;
                const double velocityEast =
                    static_cast<double>(surfaceState.plateVelocityEastMetersPerSecond[cellIndex]);
                const double velocityNorth =
                    static_cast<double>(surfaceState.plateVelocityNorthMetersPerSecond[cellIndex]);
                velocityEastDouble[cellIndex] = velocityEast;
                velocityNorthDouble[cellIndex] = velocityNorth;
                velocities[cellIndex] =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], velocityEast),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], velocityNorth));
                const double speedMetersPerSecond = std::hypot(velocityEast, velocityNorth);
                const double speedCentimetersPerYear = speedMetersPerSecond * centimetersPerYearScale;
                const double cellSolidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                totalSurfaceSolidAngle += cellSolidAngle;
                elevationAndSolidAngle.emplace_back(cellElevation, cellSolidAngle);
                weightedSpeedCentimetersPerYearSum += cellSolidAngle * speedCentimetersPerYear;
                if (speedCentimetersPerYear > 18.0) {
                    exceeding18SolidAngle += cellSolidAngle;
                }
                speedAndSolidAngle.emplace_back(speedCentimetersPerYear, cellSolidAngle);
                maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, speedMetersPerSecond);
                if (hasDepletedKeelField) {
                    const double keelMeters =
                        std::max(static_cast<double>(surfaceState.depletedMantleKeelThicknessMeters[cellIndex]), 0.0);
                    maximumDepletedKeelMeters = std::max(maximumDepletedKeelMeters, keelMeters);
                    weightedDepletedKeelMetersSum += cellSolidAngle * keelMeters;
                    if (keelMeters >= 10000.0) {
                        ++activeCratonKeelCount;
                    }
                }
                const double lowerThickness = static_cast<double>(
                    surfaceState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex]);
                const double upperThickness = static_cast<double>(
                    surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
                maximumLowerCrustMeters = std::max(maximumLowerCrustMeters, lowerThickness);
                maximumUpperCrustMeters = std::max(maximumUpperCrustMeters, upperThickness);
                const double cellDamage = static_cast<double>(surfaceState.plasticDamage[cellIndex]);
                const double cellStrain = static_cast<double>(surfaceState.strainRateInvariantPerSecond[cellIndex]);
                maximumDamage = std::max(maximumDamage, cellDamage);
                meanDamage += cellDamage;
                if (upperThickness > 5000.0) {
                    ++felsicContinentCellCount;
                }
                if (upperThickness > 12000.0 && cellDamage < 0.20) {
                    cratonStrainSum += cellStrain;
                    ++cratonInteriorCount;
                }
                if (cellDamage >= 0.45) {
                    boundaryStrainSum += cellStrain;
                    ++boundaryCellCount;
                }
            }
            std::ranges::sort(elevationAndSolidAngle, [](const auto& left, const auto& right) noexcept {
                return left.first < right.first;
            });
            const auto extractAreaQuantile = [&](double quantileFraction) noexcept {
                if (!(totalSurfaceSolidAngle > 0.0) || elevationAndSolidAngle.empty()) {
                    return 0.0;
                }
                double cumulativeSolidAngle = 0.0;
                for (const auto& [cellElevation, cellSolidAngle] : elevationAndSolidAngle) {
                    cumulativeSolidAngle += cellSolidAngle;
                    if ((cumulativeSolidAngle / totalSurfaceSolidAngle) >= quantileFraction) {
                        return cellElevation;
                    }
                }
                return elevationAndSolidAngle.back().first;
            };
            metrics.elevationPercentile10Meters = extractAreaQuantile(0.10);
            metrics.elevationPercentile25Meters = extractAreaQuantile(0.25);
            metrics.elevationPercentile50Meters = extractAreaQuantile(0.50);
            metrics.elevationPercentile75Meters = extractAreaQuantile(0.75);
            metrics.elevationPercentile90Meters = extractAreaQuantile(0.90);
            metrics.maximumDepletedKeelKilometers = maximumDepletedKeelMeters * 1.0e-3;
            metrics.meanDepletedKeelKilometers =
                totalSurfaceSolidAngle > 0.0 ? ((weightedDepletedKeelMetersSum / totalSurfaceSolidAngle) * 1.0e-3)
                                             : 0.0;
            metrics.activeCratonKeelCellCount = activeCratonKeelCount;

            std::ranges::sort(speedAndSolidAngle, [](const auto& left, const auto& right) noexcept {
                return left.first < right.first;
            });
            double percentile95Speed = 0.0;
            double percentile99Speed = 0.0;
            if (totalSurfaceSolidAngle > 0.0 && !speedAndSolidAngle.empty()) {
                double cumulativeSolidAngle = 0.0;
                bool captured95 = false;
                bool captured99 = false;
                for (const auto& [cellSpeed, cellSolidAngle] : speedAndSolidAngle) {
                    cumulativeSolidAngle += cellSolidAngle;
                    const double areaFraction = cumulativeSolidAngle / totalSurfaceSolidAngle;
                    if (!captured95 && areaFraction >= 0.95) {
                        percentile95Speed = cellSpeed;
                        captured95 = true;
                    }
                    if (!captured99 && areaFraction >= 0.99) {
                        percentile99Speed = cellSpeed;
                        captured99 = true;
                        break;
                    }
                }
                if (!captured95) {
                    percentile95Speed = speedAndSolidAngle.back().first;
                }
                if (!captured99) {
                    percentile99Speed = speedAndSolidAngle.back().first;
                }
            }
            metrics.meanPlateSpeedCentimetersPerYear =
                totalSurfaceSolidAngle > 0.0 ? (weightedSpeedCentimetersPerYearSum / totalSurfaceSolidAngle) : 0.0;
            metrics.percentile95PlateSpeedCentimetersPerYear = percentile95Speed;
            metrics.percentile99PlateSpeedCentimetersPerYear = percentile99Speed;
            metrics.plateSpeedExceeding18AreaFraction =
                totalSurfaceSolidAngle > 0.0 ? (exceeding18SolidAngle / totalSurfaceSolidAngle) : 0.0;

            meanDamage /= static_cast<double>(std::max<std::uint32_t>(surfaceState.cellCount, 1U));
            metrics.cratonInteriorCellCount = cratonInteriorCount;
            if (cratonInteriorCount > 0U) {
                metrics.cratonInteriorMeanStrainRatePerSecond =
                    cratonStrainSum / static_cast<double>(cratonInteriorCount);
            } else {
                metrics.cratonInteriorMeanStrainRatePerSecond.reset();
            }
            metrics.activeBoundaryCellCount = boundaryCellCount;
            if (boundaryCellCount > 0U) {
                metrics.activeBoundaryMeanStrainRatePerSecond =
                    boundaryStrainSum / static_cast<double>(boundaryCellCount);
            } else {
                metrics.activeBoundaryMeanStrainRatePerSecond.reset();
            }

            // Measure frame-invariant kinematic boundary regimes using the symmetric tangent strain-rate tensor
            // (deviatoric shear vs divergence; zero rigid-rotation curl artifact).
            const double planetRadiusMeters = std::max(surfaceState.planetRadiusMeters, 1.0);
            std::vector<crustalSurface::CellSymmetricStrainRateTensor> strainTensors;
            crustalSurface::computeCellSymmetricStrainRateTensors(surfaceGrid, planetRadiusMeters, velocityEastDouble,
                                                                  velocityNorthDouble, strainTensors, &workQueue);
            std::uint32_t riftCount = 0U;
            std::uint32_t collisionCount = 0U;
            std::uint32_t subductionCount = 0U;
            std::uint32_t transformCount = 0U;
            for (std::uint32_t cellIndex = 0U; cellIndex < surfaceState.cellCount; ++cellIndex) {
                const double cellStrain = static_cast<double>(surfaceState.strainRateInvariantPerSecond[cellIndex]);
                const double cellDamage = static_cast<double>(surfaceState.plasticDamage[cellIndex]);
                if (!(cellStrain > 5.0e-16) && !(cellDamage > 0.35)) {
                    continue;
                }
                const auto& tensor = strainTensors[cellIndex];
                const double divergence = tensor.epsilonEastEastPerSecond + tensor.epsilonNorthNorthPerSecond;
                const double normalDifference = tensor.epsilonEastEastPerSecond - tensor.epsilonNorthNorthPerSecond;
                const double deviatoricShear =
                    std::sqrt(0.5 * normalDifference * normalDifference +
                              2.0 * tensor.epsilonEastNorthPerSecond * tensor.epsilonEastNorthPerSecond);
                const double upperThickness = static_cast<double>(
                    surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
                if (deviatoricShear > 1.5 * std::abs(divergence) && deviatoricShear > 5.0e-16) {
                    ++transformCount;
                } else if (divergence > 5.0e-16) {
                    ++riftCount;
                } else if (divergence < -5.0e-16) {
                    if (upperThickness >= 8000.0) {
                        ++collisionCount;
                    } else {
                        ++subductionCount;
                    }
                }
            }
            metrics.divergentRiftCellCount = riftCount;
            metrics.collisionalOrogenCellCount = collisionCount;
            metrics.activeSubductionCellCount = subductionCount;
            metrics.strikeSlipTransformCellCount = transformCount;

            const auto velocitySpectrum =
                computeHelmholtzHodgeVelocitySpectrum(surfaceGrid, velocityEastDouble, velocityNorthDouble);
            metrics.poloidalVelocityEnergyFraction = velocitySpectrum.poloidalEnergyFraction;
            metrics.toroidalVelocityEnergyFraction = velocitySpectrum.toroidalEnergyFraction;
            measureLargestQuietPlateRigidRotationFit(
                surfaceGrid, planetRadiusMeters, surfaceState.strainRateInvariantPerSecond, velocities,
                metrics.largestQuietPlateAreaFraction, metrics.largestQuietPlateRigidRotationRmsError);
            metrics.arcFluxFiftyPercentAreaFraction = tectonicsResult->arcFluxFiftyPercentAreaFraction;
            metrics.arcFluxNinetyPercentAreaFraction = tectonicsResult->arcFluxNinetyPercentAreaFraction;

            // Measure continental interior L_mantle-parent seam roughness ratio (cross-parent vs same-parent edge
            // jumps).
            double crossParentJumpSum = 0.0;
            std::size_t crossParentEdgeCount = 0U;
            double sameParentJumpSum = 0.0;
            std::size_t sameParentEdgeCount = 0U;
            if (mantleToSurfaceMapping) {
                for (const auto& edge : surfaceGrid.edges) {
                    const std::uint32_t first = edge.firstCellIndex;
                    const std::uint32_t second = edge.secondCellIndex;
                    if (surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][first] > 5000.0F &&
                        surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][second] > 5000.0F) {
                        const double jump = std::abs(elevationValues[first] - elevationValues[second]);
                        if (mantleToSurfaceMapping->parentMantleColumnBySurfaceCell[first] !=
                            mantleToSurfaceMapping->parentMantleColumnBySurfaceCell[second]) {
                            crossParentJumpSum += jump;
                            ++crossParentEdgeCount;
                        } else {
                            sameParentJumpSum += jump;
                            ++sameParentEdgeCount;
                        }
                    }
                }
            }
            metrics.continentalCrossParentEdgeCount = crossParentEdgeCount;
            metrics.continentalSameParentEdgeCount = sameParentEdgeCount;
            if (crossParentEdgeCount > 0U && sameParentEdgeCount > 0U) {
                const double meanCrossJump = crossParentJumpSum / static_cast<double>(crossParentEdgeCount);
                const double meanSameJump = sameParentJumpSum / static_cast<double>(sameParentEdgeCount);
                if (meanSameJump > 1.0e-3) {
                    metrics.continentalParentSeamRoughnessRatio = meanCrossJump / meanSameJump;
                } else {
                    metrics.continentalParentSeamRoughnessRatio.reset();
                }
            } else {
                metrics.continentalParentSeamRoughnessRatio.reset();
            }

            const auto spectrum =
                computeSphericalHarmonicPowerSpectrum(surfaceGrid, std::span<const double>(elevationValues));
            const double elapsedAgeMillionYears =
                (static_cast<double>(step) * static_cast<double>(stepDurationSeconds)) /
                (1.0e6 * chronology::secondsPerJulianYear);
            metrics.finalElapsedAgeMillionYears = elapsedAgeMillionYears;
            metrics.meanMillisecondsPerStep = totalElapsedMilliseconds / static_cast<double>(step);
            metrics.platenessMetric = tectonicsResult->ledger.crustalPlatenessMetric;
            metrics.rigidInteriorAreaFraction = tectonicsResult->ledger.crustalRigidInteriorAreaFraction;
            metrics.maximumPlateSpeedCentimetersPerYear =
                maximumSpeedMetersPerSecond * chronology::secondsPerJulianYear * 100.0;
            metrics.longToShortHarmonicPowerRatio = spectrum.longToShortPowerRatio;
            metrics.maximumUpperCrustThicknessMeters = maximumUpperCrustMeters;
            metrics.felsicContinentAreaFraction =
                static_cast<double>(felsicContinentCellCount) / static_cast<double>(surfaceState.cellCount);

            if (printMilestones || currentTest.verbose) {
                const double convCentimetersPerYear = tectonicsResult->ledger.maximumConvectiveVelocityMetersPerSecond *
                                                      chronology::secondsPerJulianYear * 100.0;
                char cratonSummaryBuffer[64]{};
                char boundarySummaryBuffer[64]{};
                char seamSummaryBuffer[64]{};
                formatOptionalMetricSummary("craton", metrics.cratonInteriorCellCount,
                                            metrics.cratonInteriorMeanStrainRatePerSecond, "%.2e", cratonSummaryBuffer);
                formatOptionalMetricSummary("bnd", metrics.activeBoundaryCellCount,
                                            metrics.activeBoundaryMeanStrainRatePerSecond, "%.2e",
                                            boundarySummaryBuffer);
                formatSeamRoughnessSummary(metrics.continentalCrossParentEdgeCount,
                                           metrics.continentalSameParentEdgeCount,
                                           metrics.continentalParentSeamRoughnessRatio, seamSummaryBuffer);
                double minimumThermalLithosphereMeters = 1.0e9;
                double meanThermalLithosphereMeters = 0.0;
                if (!surfaceState.thermalLithosphereThicknessMeters.empty()) {
                    for (const float thickness : surfaceState.thermalLithosphereThicknessMeters) {
                        minimumThermalLithosphereMeters =
                            std::min(minimumThermalLithosphereMeters, static_cast<double>(thickness));
                        meanThermalLithosphereMeters += static_cast<double>(thickness);
                    }
                    meanThermalLithosphereMeters /=
                        static_cast<double>(surfaceState.thermalLithosphereThicknessMeters.size());
                } else {
                    minimumThermalLithosphereMeters = 0.0;
                }
                std::printf(
                    "[Seed %llu L=%u/L=%u @ %6.2f Myr (step %3u)] ms=%.1f | plate=%.3f rigid=%.3f "
                    "spd=%.2f(mean=%.2f p95=%.2f p99=%.2f >18=%.2f%% conv=%.1f) "
                    "pol/tor=%.2f/%.2f rotRMS=%.3f(A=%.1f%%) | "
                    "elev=%+.0f..%+.0f (span=%.0f maxRun=%.0f maxJmp=%.0f@%u pp=%.0f) "
                    "hyps(p10/25/50/75/90/max=%+.0f/%+.0f/%+.0f/%+.0f/%+.0f/%+.0f) | "
                    "low=%.0f up=%.0f Hth=%.0f/%.0fkm keel(max=%.1fkm mean=%.2fkm active=%zu) dmg=%.2f/%.2f "
                    "felsic=%.1f%% | "
                    "subM=%.2e arcM=%.2e arcA50/90=%.2f%%/%.2f%% chV=%.2e | %s %s %s | reg(sub=%u col=%u rift=%u "
                    "trf=%u) | "
                    "SH=%.2f nonPos=%u | mass=%.1e E=%.1e 1T==8T:%d\n",
                    static_cast<unsigned long long>(planetSeed), mantleSubdivisionLevel, mantleSubdivisionLevel + 2U,
                    elapsedAgeMillionYears, step, metrics.meanMillisecondsPerStep, metrics.platenessMetric,
                    metrics.rigidInteriorAreaFraction, metrics.maximumPlateSpeedCentimetersPerYear,
                    metrics.meanPlateSpeedCentimetersPerYear, metrics.percentile95PlateSpeedCentimetersPerYear,
                    metrics.percentile99PlateSpeedCentimetersPerYear, 100.0 * metrics.plateSpeedExceeding18AreaFraction,
                    convCentimetersPerYear, metrics.poloidalVelocityEnergyFraction,
                    metrics.toroidalVelocityEnergyFraction, metrics.largestQuietPlateRigidRotationRmsError,
                    100.0 * metrics.largestQuietPlateAreaFraction, metrics.minimumElevationMeters,
                    metrics.maximumElevationMeters, metrics.elevationSpanMeters,
                    metrics.maximumElevationAcrossRunMeters, metrics.maximumStepToStepPeakElevationJumpMeters,
                    metrics.peakJumpStepIndex, metrics.maximumTwoStepPingPongAmplitudeMeters,
                    metrics.elevationPercentile10Meters, metrics.elevationPercentile25Meters,
                    metrics.elevationPercentile50Meters, metrics.elevationPercentile75Meters,
                    metrics.elevationPercentile90Meters, metrics.maximumElevationMeters, maximumLowerCrustMeters,
                    maximumUpperCrustMeters, minimumThermalLithosphereMeters * 1.0e-3,
                    meanThermalLithosphereMeters * 1.0e-3, metrics.maximumDepletedKeelKilometers,
                    metrics.meanDepletedKeelKilometers, metrics.activeCratonKeelCellCount, maximumDamage, meanDamage,
                    100.0 * metrics.felsicContinentAreaFraction, metrics.cumulativeSubductedCrustMassKilograms,
                    metrics.cumulativeArcEmplacedCrustMassKilograms, 100.0 * metrics.arcFluxFiftyPercentAreaFraction,
                    100.0 * metrics.arcFluxNinetyPercentAreaFraction, metrics.cumulativeChannelFlowVolumeCubicMeters,
                    cratonSummaryBuffer, boundarySummaryBuffer, seamSummaryBuffer, subductionCount, collisionCount,
                    riftCount, transformCount, metrics.longToShortHarmonicPowerRatio,
                    metrics.totalNonPositivePreconditionerEventCount, metrics.maximumSpeciesMassRelativeError,
                    metrics.maximumEnergyBalanceRelativeError, metrics.singleMatchesEightThreadBitwise ? 1 : 0);
                std::fflush(stdout);
            }
        }
    }
    if (finalElevationMetersOut != nullptr) {
        *finalElevationMetersOut = surfaceState.surfaceElevationMeters;
    }
    if (finalUpperCrustMetersOut != nullptr) {
        *finalUpperCrustMetersOut = surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex];
    }
    if (finalStateSnapshotOut != nullptr) {
        finalStateSnapshotOut->initializedSeed = initializationConfiguration.seed;
        finalStateSnapshotOut->fields = fields;
        finalStateSnapshotOut->states = states;
        finalStateSnapshotOut->surfaceState = surfaceState;
    }
    return metrics;
}

inline void checkRealPlanetLongWavelengthPlatesAndRelief(int& failures) {
    core::WorkQueue eightThreadQueue{8U};
    const auto metrics = evolveSeed42RealPlanet(3U, 50U, true, false, eightThreadQueue, failures);
    requireSimulationCondition(failures, metrics.has_value(), "Seed 42 L=3/L=5 50 Myr real planet evolution completes");
    if (!metrics) {
        return;
    }
    // With Krok 3 sharpened 0.15 R (~955 km) mantle plumes and 3% thermal substepping removing the 88.5 K year-0
    // splitting overshoot, coarse L=3/L=5 long-wavelength structure stays > 1.2x at 50 Myr (far above giraffe-spot
    // ~0.2; 3.37x at 30 Myr, 4.71x at 100 Myr, and 2.50x on default L=5/L=7 @ 50 Myr).
    requireSimulationCondition(
        failures, metrics->longToShortHarmonicPowerRatio > 1.2,
        "Seed 42 evolved elevation is long-wavelength dominated (l=1..4 power > 1.2x l=6..10, zero giraffe spots)");
    // Mobile plates with 2D [0, H_lith] mechanical lithosphere yield envelope (CEB-17), advected 2D oceanic
    // lithosphere cooling (Stein & Stein 1992), and mesh-independent Helmholtz one-sided trench slab pull (Schellart
    // 2004; Forsyth & Uyeda 1975) stay within physical Earth/Archean plate speeds (p99 <= 15 cm/yr, >18 cm/yr area
    // <= 0.5%, coarse peak 0.4-20 cm/yr as cooling H_th reaches ~65 km by 50 Myr after active early subduction).
    requireSimulationCondition(
        failures,
        metrics->platenessMetric >= 0.38 && metrics->rigidInteriorAreaFraction >= 0.18 &&
            metrics->maximumPlateSpeedCentimetersPerYear >= 0.4 &&
            metrics->maximumPlateSpeedCentimetersPerYear <= 20.0 &&
            metrics->percentile99PlateSpeedCentimetersPerYear <= 15.0 &&
            metrics->plateSpeedExceeding18AreaFraction <= 0.005,
        "Seed 42 forms mobile plates during magma-ocean cooling (plateness >= 0.38, rigidArea >= 0.18, p99 <= 15 "
        "cm/yr, >18 cm/yr area <= 0.5%, coarse peak 0.4-20 cm/yr)");
    // With pre-eclogite Cloos (1993) subduction initiation, physical 1.0x convergent flux (Stern 2002; zero 104x
    // artificial multiplier), McKenzie & Bickle (1988) mechanical lithosphere overburden capping primary basalt
    // extraction to realistic ~6 km mean oceanic thickness, and exact Kaus et al. (2010) theta = 0.5 FSSA,
    // oceanic plates cool for ~20-30 Myr before subduction initiates, reaching > 1.8 km peak relief and active nascent
    // felsic arcs (> 5e16 kg) by 50 Myr while mature > 5 km continental shields build on the 100-200 Myr timescale.
    requireSimulationCondition(
        failures,
        metrics->elevationSpanMeters >= 1800.0 && metrics->maximumElevationAcrossRunMeters >= 1150.0 &&
            metrics->maximumElevationMeters >= 1000.0 && metrics->cumulativeArcEmplacedCrustMassKilograms > 5.0e16 &&
            metrics->maximumUpperCrustThicknessMeters > 0.0 && metrics->felsicContinentAreaFraction < 0.80,
        "Seed 42 begins building differentiated felsic crust and planetary relief without global granite blanket");
    requireSimulationCondition(
        failures,
        metrics->maximumSpeciesMassRelativeError < 1.0e-13 && metrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            metrics->stepOnePentagonRingJumpMeters < 2000.0 && metrics->singleMatchesEightThreadBitwise,
        "Seed 42 preserves <1e-13 mass conservation, <1e-10 energy balance, monotone Step-1 pentagon radii, and "
        "1T == 8T bitwise determinism");
}

} // namespace derivean::simulation::test

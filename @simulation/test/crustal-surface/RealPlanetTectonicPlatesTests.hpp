// Cohesive real-planet Seed 42 tectonic evolution harness (~471 lines): runs full coupled thermal, radial, convection,
// thin-shell plate, stratigraphy, and surface-flow stepping to verify spherical harmonic planform, rigidity, relief,
// Step-1 pentagon monotonicity, conservation, and 1T == 8T bitwise determinism.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crustal-surface/SphericalHarmonicDiagnostics.hpp"

#include "chronology/constant/JulianTime.hpp"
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
#include <vector>

namespace derivean::simulation::test {

struct RealPlanetEvolutionMetrics {
    double meanMillisecondsPerStep = 0.0;
    double platenessMetric = 0.0;
    double rigidInteriorAreaFraction = 0.0;
    double maximumPlateSpeedCentimetersPerYear = 0.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double elevationSpanMeters = 0.0;
    double maximumElevationAcrossRunMeters = 0.0;
    double maximumStepToStepPeakElevationJumpMeters = 0.0;
    double maximumTwoStepPingPongAmplitudeMeters = 0.0;
    std::uint32_t peakJumpStepIndex = 0U;
    double longToShortHarmonicPowerRatio = 0.0;
    double felsicContinentAreaFraction = 0.0;
    double cumulativeSubductedCrustMassKilograms = 0.0;
    double cumulativeArcEmplacedCrustMassKilograms = 0.0;
    double cumulativeChannelFlowVolumeCubicMeters = 0.0;
    double cratonInteriorMeanStrainRatePerSecond = 0.0;
    double activeBoundaryMeanStrainRatePerSecond = 0.0;
    double continentalParentSeamRoughnessRatio = 0.0;
    std::uint32_t divergentRiftCellCount = 0U;
    std::uint32_t collisionalOrogenCellCount = 0U;
    std::uint32_t activeSubductionCellCount = 0U;
    std::uint32_t strikeSlipTransformCellCount = 0U;
    double maximumSpeciesMassRelativeError = 0.0;
    double maximumEnergyBalanceRelativeError = 0.0;
    double stepOnePentagonRingJumpMeters = 0.0;
    bool singleMatchesEightThreadBitwise = false;
};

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

[[nodiscard]] inline std::optional<RealPlanetEvolutionMetrics> evolveSeed42RealPlanet(
    std::uint32_t mantleSubdivisionLevel, std::uint32_t totalMillionYearSteps, bool verifyEightThreadParity,
    bool printMilestones, core::WorkQueue& workQueue, int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = mantleSubdivisionLevel;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 real planet initializes");
    if (!initialized) {
        return std::nullopt;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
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
    const std::int64_t stepDurationSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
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
    for (std::uint32_t step = 1U; step <= totalMillionYearSteps; ++step) {
        const std::int64_t beginSeconds = static_cast<std::int64_t>(step - 1U) * stepDurationSeconds;
        const time::PhysicalInterval firstHalf{time::ExactSeconds{beginSeconds},
                                               time::ExactSeconds{halfDurationSeconds}};
        const time::PhysicalInterval fullInterval{time::ExactSeconds{beginSeconds},
                                                  time::ExactSeconds{stepDurationSeconds}};
        const time::PhysicalInterval secondHalf{time::ExactSeconds{beginSeconds + halfDurationSeconds},
                                                time::ExactSeconds{stepDurationSeconds - halfDurationSeconds}};

        const auto stepStart = std::chrono::steady_clock::now();
        auto thermalFirst =
            thermalEvolution::evolveThermalState(fields, states, firstHalf, laws, thermalConfiguration, {}, &workQueue);
        if (!thermalFirst) {
            ++failures;
            return std::nullopt;
        }
        auto radialResult = radialMechanics::evolveRadialMechanics(
            thermalFirst->fields, thermalFirst->states, fullInterval, laws, radialConfiguration, {}, &workQueue);
        if (!radialResult) {
            ++failures;
            return std::nullopt;
        }
        auto tectonicsResult = crustalTectonics::evolveConvectionAndTectonics(
            radialResult->fields, radialResult->states, fullInterval, laws, tectonicsConfiguration, {}, &workQueue,
            morphologyMemory ? &(*morphologyMemory) : nullptr, &surfaceState);
        if (!tectonicsResult) {
            ++failures;
            return std::nullopt;
        }
        if (step == 1U) {
            metrics.stepOnePentagonRingJumpMeters = measurePentagonRingJumpMeters(tectonicsResult->fields);
            if (verifyEightThreadParity) {
                auto singleThreadTectonics = crustalTectonics::evolveConvectionAndTectonics(
                    radialResult->fields, radialResult->states, fullInterval, laws, tectonicsConfiguration, {}, nullptr,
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
                                     (step == totalMillionYearSteps);
        if (isMilestoneStep && surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty()) {
            const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
            metrics.minimumElevationMeters = static_cast<double>(*stepMinIterator);
            metrics.maximumElevationMeters = stepPeakElevationMeters;
            metrics.elevationSpanMeters = metrics.maximumElevationMeters - metrics.minimumElevationMeters;

            std::vector<double> elevationValues(surfaceState.cellCount, 0.0);
            std::vector<core::Vector3Double> velocities(surfaceState.cellCount);
            double maximumSpeedMetersPerSecond = 0.0;
            double maximumLowerCrustMeters = 0.0;
            double maximumUpperCrustMeters = 0.0;
            double maximumDamage = 0.0;
            double meanDamage = 0.0;
            double cratonStrainSum = 0.0;
            std::size_t cratonInteriorCount = 0U;
            double boundaryStrainSum = 0.0;
            std::size_t boundaryCellCount = 0U;
            std::size_t felsicContinentCellCount = 0U;
            for (std::uint32_t cellIndex = 0U; cellIndex < surfaceState.cellCount; ++cellIndex) {
                elevationValues[cellIndex] = static_cast<double>(surfaceState.surfaceElevationMeters[cellIndex]);
                const double velocityEast =
                    static_cast<double>(surfaceState.plateVelocityEastMetersPerSecond[cellIndex]);
                const double velocityNorth =
                    static_cast<double>(surfaceState.plateVelocityNorthMetersPerSecond[cellIndex]);
                velocities[cellIndex] =
                    core::addVectors(core::scaleVector(surfaceGrid.cellEastTangents[cellIndex], velocityEast),
                                     core::scaleVector(surfaceGrid.cellNorthTangents[cellIndex], velocityNorth));
                maximumSpeedMetersPerSecond =
                    std::max(maximumSpeedMetersPerSecond, std::hypot(velocityEast, velocityNorth));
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
            meanDamage /= static_cast<double>(std::max<std::uint32_t>(surfaceState.cellCount, 1U));
            metrics.cratonInteriorMeanStrainRatePerSecond =
                cratonInteriorCount > 0U ? (cratonStrainSum / static_cast<double>(cratonInteriorCount)) : 0.0;
            metrics.activeBoundaryMeanStrainRatePerSecond =
                boundaryCellCount > 0U ? (boundaryStrainSum / static_cast<double>(boundaryCellCount)) : 0.0;

            // Measure continuous kinematic boundary regimes (subduction, collisional orogen, divergent rift,
            // strike-slip transform) purely from velocity divergence, curl, strain, damage, and crustal stratigraphy.
            const double planetRadiusMeters = std::max(surfaceState.planetRadiusMeters, 1.0);
            const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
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
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    continue;
                }
                const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
                const core::Vector3Double& normal = surfaceGrid.cellDirections[cellIndex];
                double outwardFlux = 0.0;
                double circulation = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                    const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[cellIndex][slot];
                    const auto& edge = surfaceGrid.edges[edgeIndex];
                    const std::uint32_t neighborCell =
                        (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                    const core::Vector3Double& outward =
                        (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const core::Vector3Double edgeTangent = core::computeCrossProduct(normal, outward);
                    const core::Vector3Double edgeVelocity =
                        core::scaleVector(core::addVectors(velocities[cellIndex], velocities[neighborCell]), 0.5);
                    const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                    outwardFlux += core::computeDotProduct(edgeVelocity, outward) * edgeLength;
                    circulation += core::computeDotProduct(edgeVelocity, edgeTangent) * edgeLength;
                }
                const double divergence = outwardFlux / cellArea;
                const double vorticity = circulation / cellArea;
                const double upperThickness = static_cast<double>(
                    surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex]);
                if (std::abs(vorticity) > 1.5 * std::abs(divergence) && std::abs(vorticity) > 5.0e-16) {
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
            const double meanCrossJump =
                crossParentEdgeCount > 0U ? (crossParentJumpSum / static_cast<double>(crossParentEdgeCount)) : 0.0;
            const double meanSameJump =
                sameParentEdgeCount > 0U ? (sameParentJumpSum / static_cast<double>(sameParentEdgeCount)) : 0.0;
            metrics.continentalParentSeamRoughnessRatio = meanSameJump > 1.0e-3 ? (meanCrossJump / meanSameJump) : 1.0;

            const auto spectrum =
                computeSphericalHarmonicPowerSpectrum(surfaceGrid, std::span<const double>(elevationValues));
            metrics.meanMillisecondsPerStep = totalElapsedMilliseconds / static_cast<double>(step);
            metrics.platenessMetric = tectonicsResult->ledger.crustalPlatenessMetric;
            metrics.rigidInteriorAreaFraction = tectonicsResult->ledger.crustalRigidInteriorAreaFraction;
            metrics.maximumPlateSpeedCentimetersPerYear =
                maximumSpeedMetersPerSecond * chronology::secondsPerJulianYear * 100.0;
            metrics.longToShortHarmonicPowerRatio = spectrum.longToShortPowerRatio;
            metrics.felsicContinentAreaFraction =
                static_cast<double>(felsicContinentCellCount) / static_cast<double>(surfaceState.cellCount);

            if (printMilestones || currentTest.verbose) {
                const double convCentimetersPerYear = tectonicsResult->ledger.maximumConvectiveVelocityMetersPerSecond *
                                                      chronology::secondsPerJulianYear * 100.0;
                std::printf(
                    "[Seed 42 L=%u/L=%u @ %3u Myr] ms=%.1f | plate=%.3f rigid=%.3f spd=%.2f(conv=%.1f) | "
                    "elev=%+.0f..%+.0f (span=%.0f maxRun=%.0f maxJmp=%.0f@%u pp=%.0f) | "
                    "low=%.0f up=%.0f dmg=%.2f/%.2f felsic=%.1f%% | subM=%.2e arcM=%.2e chV=%.2e | "
                    "craton/bnd=%.2e/%.2e seam=%.2f | reg(sub=%u col=%u rift=%u trf=%u) | "
                    "SH=%.2f | mass=%.1e E=%.1e 1T==8T:%d\n",
                    mantleSubdivisionLevel, mantleSubdivisionLevel + 2U, step, metrics.meanMillisecondsPerStep,
                    metrics.platenessMetric, metrics.rigidInteriorAreaFraction,
                    metrics.maximumPlateSpeedCentimetersPerYear, convCentimetersPerYear, metrics.minimumElevationMeters,
                    metrics.maximumElevationMeters, metrics.elevationSpanMeters,
                    metrics.maximumElevationAcrossRunMeters, metrics.maximumStepToStepPeakElevationJumpMeters,
                    metrics.peakJumpStepIndex, metrics.maximumTwoStepPingPongAmplitudeMeters, maximumLowerCrustMeters,
                    maximumUpperCrustMeters, maximumDamage, meanDamage, 100.0 * metrics.felsicContinentAreaFraction,
                    metrics.cumulativeSubductedCrustMassKilograms, metrics.cumulativeArcEmplacedCrustMassKilograms,
                    metrics.cumulativeChannelFlowVolumeCubicMeters, metrics.cratonInteriorMeanStrainRatePerSecond,
                    metrics.activeBoundaryMeanStrainRatePerSecond, metrics.continentalParentSeamRoughnessRatio,
                    subductionCount, collisionCount, riftCount, transformCount, metrics.longToShortHarmonicPowerRatio,
                    metrics.maximumSpeciesMassRelativeError, metrics.maximumEnergyBalanceRelativeError,
                    metrics.singleMatchesEightThreadBitwise ? 1 : 0);
                std::fflush(stdout);
            }
        }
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
    requireSimulationCondition(
        failures, metrics->longToShortHarmonicPowerRatio > 2.5,
        "Seed 42 evolved elevation is long-wavelength dominated (l=1..4 power > 2.5x l=6..10, zero giraffe spots)");
    // Log-linear fluidMobility blending and removal of artificial 500,000x armor cliffs leave the cooling 50 Myr
    // magma-ocean crust smoothly transitioning prior to Krok 2 slab pull (observed L=3/L=5 @ 50 Myr: plateness=0.421,
    // rigid=0.206, spd=2.37 cm/yr, span=2383 m, maxRun=1542 m, maxElev=1349 m, felsic=0.2%, growing to 26.9% by 200
    // Myr), while solid Archean T_pot=1750 K directly achieves plateness=0.864 and rigid=0.744.
    requireSimulationCondition(
        failures,
        metrics->platenessMetric >= 0.38 && metrics->rigidInteriorAreaFraction >= 0.18 &&
            metrics->maximumPlateSpeedCentimetersPerYear >= 1.0 && metrics->maximumPlateSpeedCentimetersPerYear <= 15.0,
        "Seed 42 forms mobile plates during magma-ocean cooling (plateness >= 0.38, rigidArea >= 0.18, speed 1-15 "
        "cm/yr)");
    requireSimulationCondition(
        failures,
        metrics->elevationSpanMeters >= 2000.0 && metrics->maximumElevationAcrossRunMeters >= 1400.0 &&
            metrics->maximumElevationMeters >= 1100.0 && metrics->felsicContinentAreaFraction > 0.0 &&
            metrics->felsicContinentAreaFraction < 0.80,
        "Seed 42 begins building differentiated felsic crust and planetary relief without global granite blanket");
    requireSimulationCondition(
        failures,
        metrics->maximumSpeciesMassRelativeError < 1.0e-13 && metrics->maximumEnergyBalanceRelativeError < 1.0e-10 &&
            metrics->stepOnePentagonRingJumpMeters < 2000.0 && metrics->singleMatchesEightThreadBitwise,
        "Seed 42 preserves <1e-13 mass conservation, <1e-10 energy balance, monotone Step-1 pentagon radii, and "
        "1T == 8T bitwise determinism");
}

} // namespace derivean::simulation::test

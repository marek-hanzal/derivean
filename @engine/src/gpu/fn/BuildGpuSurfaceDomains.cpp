// Cohesive multi-domain surface continuum initializer with spatially resolved 3x3 SCVT planet patches and bounded zero-mean normalization (390 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::gpu {

namespace {

constexpr double kDomainThreeHalfSpanMeters =
    0.5 * static_cast<double>(gpuSurfaceDomainDimension) * static_cast<double>(gpuSurfaceDomainSpacingMeters[3]);

double bilinearSamplePatch3x3(
    const std::array<double, 9>& values,
    double localEastMeters,
    double localNorthMeters
) noexcept {
    const double u = std::clamp(localEastMeters / kDomainThreeHalfSpanMeters + 1.0, 0.0, 2.0);
    const double v = std::clamp(localNorthMeters / kDomainThreeHalfSpanMeters + 1.0, 0.0, 2.0);
    const int i0 = (u < 1.0) ? 0 : 1;
    const int j0 = (v < 1.0) ? 0 : 1;
    const double tu = u - static_cast<double>(i0);
    const double tv = v - static_cast<double>(j0);
    const double v00 = values[static_cast<std::size_t>(j0 * 3 + i0)];
    const double v10 = values[static_cast<std::size_t>(j0 * 3 + (i0 + 1))];
    const double v01 = values[static_cast<std::size_t>((j0 + 1) * 3 + i0)];
    const double v11 = values[static_cast<std::size_t>((j0 + 1) * 3 + (i0 + 1))];
    const double bottom = v00 + (v10 - v00) * tu;
    const double top = v01 + (v11 - v01) * tu;
    return bottom + (top - bottom) * tv;
}

} // namespace

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    SurfacePlanetSpatialPatch patch{};
    if (planetGrid.totalCellCount == 0U || livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount) {
        return patch;
    }

    const double planetRadius = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    constexpr std::array<double, 3> offsetsMeters = {
        -kDomainThreeHalfSpanMeters, 0.0, kDomainThreeHalfSpanMeters
    };
    std::uint32_t hintTriangleIndex = 0U;

    for (int northIdx = 0; northIdx < 3; ++northIdx) {
        for (int eastIdx = 0; eastIdx < 3; ++eastIdx) {
            const double eastMeters = offsetsMeters[static_cast<std::size_t>(eastIdx)];
            const double northMeters = offsetsMeters[static_cast<std::size_t>(northIdx)];
            const double distanceMeters = std::hypot(eastMeters, northMeters);
            simulation::math::Vector3Double sampleDirection = surfaceAnchor.anchorDirection;
            if (distanceMeters > 1.0e-6) {
                const double angleRadians = distanceMeters / planetRadius;
                const simulation::math::Vector3Double tangentUnit = simulation::math::scaleVector(
                    simulation::math::addVectors(
                        simulation::math::scaleVector(surfaceAnchor.eastAxis, eastMeters),
                        simulation::math::scaleVector(surfaceAnchor.northAxis, northMeters)
                    ),
                    1.0 / distanceMeters
                );
                sampleDirection = simulation::math::normalizeVector(simulation::math::addVectors(
                    simulation::math::scaleVector(surfaceAnchor.anchorDirection, std::cos(angleRadians)),
                    simulation::math::scaleVector(tangentUnit, std::sin(angleRadians))
                ));
            }
            const auto continuousSample = simulation::planet::samplePlanetContinuousWithHint(
                planetGrid, planetConfiguration, livePlanetState, sampleDirection, hintTriangleIndex
            );
            const std::size_t slot = static_cast<std::size_t>(northIdx * 3 + eastIdx);
            patch.specificEnthalpyEquivalentKelvin[slot] = continuousSample.specificEnthalpyEquivalentKelvin;
            patch.surfaceElevationOffsetMeters[slot] = continuousSample.surfaceElevationOffsetMeters;
            patch.thermalColumnDepthMeters[slot] = std::max(continuousSample.fluidDepthMeters, 1.0e-3);
        }
    }
    patch.hasSpatialSamples = true;
    return patch;
}

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomains(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool
) {
    const SurfacePlanetSpatialPatch spatialPatch = sampleSurfacePlanetSpatialPatch(
        planetGrid, planetConfiguration, livePlanetState, surfaceAnchor
    );
    const double anchorEnthalpy = spatialPatch.hasSpatialSamples
        ? spatialPatch.specificEnthalpyEquivalentKelvin[4]
        : simulation::planet::samplePlanetContinuousAtDirection(
              planetGrid, planetConfiguration, livePlanetState, surfaceAnchor.anchorDirection
          ).specificEnthalpyEquivalentKelvin;
    const double anchorDepth = spatialPatch.hasSpatialSamples
        ? spatialPatch.thermalColumnDepthMeters[4]
        : planetConfiguration.referenceFluidDepthMeters;
    return buildGpuInitialSurfaceDomainsFromAnchorConditions(
        planetConfiguration,
        anchorEnthalpy,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        elapsedSimulationSeconds,
        performanceThreadPool,
        anchorDepth,
        spatialPatch.hasSpatialSamples ? &spatialPatch : nullptr
    );
}

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomainsFromAnchorConditions(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool,
    double anchorThermalColumnDepthMeters,
    const SurfacePlanetSpatialPatch* spatialPatch
) {
    std::vector<GpuSurfaceCellState> allDomainStates(gpuSurfaceTotalCellCount);

    struct CoherentWaveMode {
        double waveVectorEastRadiansPerMeter = 0.0;
        double waveVectorNorthRadiansPerMeter = 0.0;
        double amplitudeMeters = 0.0;
        double phaseRadians = 0.0;
        double temperatureAmplitudeKelvin = 0.0;
        double temperaturePhaseRadians = 0.0;
        double waveSpeedMetersPerSecond = 0.0;
    };

    constexpr std::size_t modeCount = 10U;
    constexpr std::array<double, modeCount> wavelengthsMeters = {
        3.2, 7.5, 18.0, 42.0, 110.0, 260.0, 640.0, 1500.0, 3600.0, 8200.0
    };
    constexpr std::array<double, modeCount> waveAmplitudesMeters = {
        0.045, 0.075, 0.11, 0.15, 0.19, 0.24, 0.28, 0.32, 0.35, 0.38
    };
    constexpr std::array<double, modeCount> temperatureAmplitudesKelvin = {
        12.0, 16.0, 20.0, 26.0, 32.0, 38.0, 46.0, 54.0, 64.0, 74.0
    };

    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double twoPi = 2.0 * std::numbers::pi;
    const std::uint64_t seedValue =
        planetConfiguration.randomSeed ^ (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL);

    std::array<CoherentWaveMode, modeCount> waveModes{};
    for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
        const double angleRadians =
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 1ULL) * std::numbers::pi;
        const double waveNumber = twoPi / wavelengthsMeters[modeIndex];
        const double airyAngularFrequency = std::sqrt(gravity * waveNumber);
        waveModes[modeIndex] = CoherentWaveMode{
            waveNumber * std::cos(angleRadians),
            waveNumber * std::sin(angleRadians),
            waveAmplitudesMeters[modeIndex],
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 2ULL) * std::numbers::pi,
            temperatureAmplitudesKelvin[modeIndex],
            simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 3ULL) * std::numbers::pi,
            airyAngularFrequency,
        };
    }

    const double initMinimumEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        planetConfiguration.minimumTemperatureKelvin, primaryFluidMaterial
    );
    const double effectiveFloorTemperatureKelvin =
        planetConfiguration.enableRadiativeCoolingToSpace
            ? std::min(planetConfiguration.minimumTemperatureKelvin, planetConfiguration.spaceBackgroundTemperatureKelvin)
            : planetConfiguration.minimumTemperatureKelvin;
    const double effectiveFloorEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        effectiveFloorTemperatureKelvin, primaryFluidMaterial
    );
    const double maximumEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        planetConfiguration.maximumTemperatureKelvin, primaryFluidMaterial
    );
    const double targetMeanEnthalpy = std::clamp(
        anchorSpecificEnthalpyEquivalentKelvin,
        effectiveFloorEnthalpy,
        maximumEnthalpy
    );
    // Honor minimumTemperatureKelvin for sub-grid anomalies when the planet is at/above the initialization floor,
    // without lifting a radiatively cooled planet back up to the initialization floor (#78).
    const double anomalyFloorEnthalpy =
        (targetMeanEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
    const float thermodynamicMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(primaryFluidMaterial));
    const float physicalThermalColumnDepthMeters = static_cast<float>(std::max(
        (anchorThermalColumnDepthMeters > 0.0) ? anchorThermalColumnDepthMeters : planetConfiguration.referenceFluidDepthMeters,
        1.0e-3
    ));
    const double thermalAnomalyScale =
        (planetConfiguration.initialTemperatureAnomalyKelvin > 0.0)
            ? (planetConfiguration.initialTemperatureAnomalyKelvin / 250.0)
            : 0.0;

    std::vector<double> rawEnthalpyAnomalies(gpuSurfaceTotalCellCount, 0.0);

    const std::uint32_t totalRowWorkItems = gpuSurfaceDomainCount * gpuSurfaceDomainDimension;
    performanceThreadPool.executeParallelFor(totalRowWorkItems, [&](std::uint32_t rowWorkIndex) {
        const std::uint32_t domainIndex = rowWorkIndex / gpuSurfaceDomainDimension;
        const std::uint32_t northIndex = rowWorkIndex % gpuSurfaceDomainDimension;

        const double cellSpacingMeters = static_cast<double>(gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double referenceDepthMeters = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
        const double halfSpanMeters = 0.5 * static_cast<double>(gpuSurfaceDomainDimension) * cellSpacingMeters;
        const double minimumResolvableWavelength = cellSpacingMeters * 5.0;

        const double centerNorthMeters = (static_cast<double>(northIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
        const std::size_t baseOffset =
            static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain +
            static_cast<std::size_t>(northIndex) * gpuSurfaceDomainDimension;

        for (std::uint32_t eastIndex = 0; eastIndex < gpuSurfaceDomainDimension; ++eastIndex) {
            const double centerEastMeters = (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;

            double surfaceElevationAnomalyMeters = 0.0;
            double velocityEastMetersPerSecond = 0.0;
            double velocityNorthMetersPerSecond = 0.0;
            double enthalpyAnomalyKelvin = 0.0;

            for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
                if (wavelengthsMeters[modeIndex] < minimumResolvableWavelength) {
                    continue;
                }
                const CoherentWaveMode& mode = waveModes[modeIndex];
                const double phase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds +
                    mode.phaseRadians;
                const double waveContributionMeters = mode.amplitudeMeters * std::cos(phase);
                surfaceElevationAnomalyMeters += waveContributionMeters;

                const double waveNumberMagnitude = std::sqrt(
                    mode.waveVectorEastRadiansPerMeter * mode.waveVectorEastRadiansPerMeter +
                    mode.waveVectorNorthRadiansPerMeter * mode.waveVectorNorthRadiansPerMeter
                );
                const double orbitalSpeed = waveContributionMeters * mode.waveSpeedMetersPerSecond;
                velocityEastMetersPerSecond += orbitalSpeed * (mode.waveVectorEastRadiansPerMeter / waveNumberMagnitude);
                velocityNorthMetersPerSecond += orbitalSpeed * (mode.waveVectorNorthRadiansPerMeter / waveNumberMagnitude);

                const double temperaturePhase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds * 0.25 +
                    mode.temperaturePhaseRadians;
                enthalpyAnomalyKelvin += mode.temperatureAmplitudeKelvin * thermalAnomalyScale * std::sin(temperaturePhase);
            }

            const bool useSpatialPatch = (spatialPatch != nullptr && spatialPatch->hasSpatialSamples);
            const double cellBedrockElevationMeters = useSpatialPatch
                ? bilinearSamplePatch3x3(spatialPatch->surfaceElevationOffsetMeters, centerEastMeters, centerNorthMeters)
                : 0.0;
            const double spatialPlanetEnthalpyDelta = useSpatialPatch
                ? (bilinearSamplePatch3x3(spatialPatch->specificEnthalpyEquivalentKelvin, centerEastMeters, centerNorthMeters) -
                   anchorSpecificEnthalpyEquivalentKelvin)
                : 0.0;
            const float cellThermalColumnDepthMeters = useSpatialPatch
                ? static_cast<float>(std::max(
                      bilinearSamplePatch3x3(spatialPatch->thermalColumnDepthMeters, centerEastMeters, centerNorthMeters),
                      1.0e-3
                  ))
                : physicalThermalColumnDepthMeters;

            const double depthMeters = std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            const std::size_t cellFlatIndex = baseOffset + eastIndex;
            rawEnthalpyAnomalies[cellFlatIndex] = enthalpyAnomalyKelvin + spatialPlanetEnthalpyDelta;

            // Store unscaled velocity components temporarily; final momentum and phase equilibrium
            // are materialized once bounded zero-mean depth and enthalpy are enforced per domain (#78).
            allDomainStates[cellFlatIndex] = GpuSurfaceCellState{
                static_cast<float>(depthMeters),
                static_cast<float>(velocityEastMetersPerSecond),
                static_cast<float>(velocityNorthMetersPerSecond),
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                static_cast<float>(cellBedrockElevationMeters),
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                thermodynamicMaterialIndex,
                cellThermalColumnDepthMeters,
            };
        }
    });

    // Enforce exact discrete zero-mean sub-grid mass and total enthalpy (sensible + latent) per domain
    // without clipping drift near configured temperature/enthalpy bounds (#78).
    const double upperHeadroom = std::max(0.0, maximumEnthalpy - targetMeanEnthalpy);
    const double lowerHeadroom = std::max(0.0, targetMeanEnthalpy - anomalyFloorEnthalpy);

    performanceThreadPool.executeParallelFor(gpuSurfaceDomainCount, [&](std::uint32_t domainIndex) {
        const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain;
        const double referenceDepth = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);

        double depthSum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            depthSum += static_cast<double>(allDomainStates[domainStart + offset].fluidDepthMeters);
        }
        const double meanDepthError =
            (depthSum / static_cast<double>(gpuSurfaceCellsPerDomain)) - referenceDepth;

        double correctedDepthSum = 0.0;
        double weightedAnomalySum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double oldDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
            const double correctedDepth = std::max(referenceDepth * 0.25, oldDepth - meanDepthError);
            cell.fluidDepthMeters = static_cast<float>(correctedDepth);
            const double storedDepth = static_cast<double>(cell.fluidDepthMeters);
            correctedDepthSum += storedDepth;
            weightedAnomalySum += storedDepth * rawEnthalpyAnomalies[domainStart + offset];
        }

        const double meanAnomaly = (correctedDepthSum > 0.0) ? (weightedAnomalySum / correctedDepthSum) : 0.0;
        double maxPositiveDeviation = 0.0;
        double maxNegativeDeviation = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            const double centeredDelta = rawEnthalpyAnomalies[domainStart + offset] - meanAnomaly;
            maxPositiveDeviation = std::max(maxPositiveDeviation, centeredDelta);
            maxNegativeDeviation = std::max(maxNegativeDeviation, -centeredDelta);
        }

        double boundedAnomalyScale = 1.0;
        if (maxPositiveDeviation > 0.0) {
            boundedAnomalyScale = std::min(boundedAnomalyScale, upperHeadroom / maxPositiveDeviation);
        }
        if (maxNegativeDeviation > 0.0) {
            boundedAnomalyScale = std::min(boundedAnomalyScale, lowerHeadroom / maxNegativeDeviation);
        }

        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double storedDepth = static_cast<double>(cell.fluidDepthMeters);
            const double velocityEast = static_cast<double>(cell.momentumEastMetersSquaredPerSecond);
            const double velocityNorth = static_cast<double>(cell.momentumNorthMetersSquaredPerSecond);
            const double centeredDelta = rawEnthalpyAnomalies[domainStart + offset] - meanAnomaly;
            const double correctedEnthalpy = std::clamp(
                targetMeanEnthalpy + boundedAnomalyScale * centeredDelta,
                anomalyFloorEnthalpy,
                maximumEnthalpy
            );
            const auto equilibrium =
                simulation::material::equilibratePhaseFromEnthalpy(correctedEnthalpy, primaryFluidMaterial);
            const double mobileFraction =
                simulation::material::computeMobileLiquidFraction(equilibrium.solidFraction);
            const double exactDepthEnthalpy = storedDepth * correctedEnthalpy;
            const float depthEnthalpyHigh = static_cast<float>(exactDepthEnthalpy);
            const float depthEnthalpyLow = static_cast<float>(exactDepthEnthalpy - static_cast<double>(depthEnthalpyHigh));
            cell.momentumEastMetersSquaredPerSecond = static_cast<float>(storedDepth * velocityEast * mobileFraction);
            cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(storedDepth * velocityNorth * mobileFraction);
            cell.depthTemperatureProduct = depthEnthalpyHigh;
            cell.depthTemperatureProductLow = depthEnthalpyLow;
            cell.cumulativeRadiatedDepthTemperatureLow = 0.0f;
            cell.thermodynamicMaterialIndex = thermodynamicMaterialIndex;
            cell.thermalColumnDepthMeters = physicalThermalColumnDepthMeters;
            cell.temperatureKelvin = static_cast<float>(equilibrium.temperatureKelvin);
            cell.solidFraction = static_cast<float>(equilibrium.solidFraction);
            cell.gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));
        }
    });

    return allDomainStates;
}

} // namespace derivean::engine::gpu

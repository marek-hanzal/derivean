// Cohesive multi-domain surface continuum initializer with bounded zero-mean mass/enthalpy normalization and physical column depth (288 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "planet/fn/InspectPlanetState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::gpu {

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomains(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool
) {
    const simulation::planet::PlanetContinuousSample anchorSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid, planetConfiguration, livePlanetState, surfaceAnchor.anchorDirection
        );
    return buildGpuInitialSurfaceDomainsFromAnchorConditions(
        planetConfiguration,
        anchorSample.specificEnthalpyEquivalentKelvin,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        elapsedSimulationSeconds,
        performanceThreadPool,
        anchorSample.fluidDepthMeters
    );
}

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomainsFromAnchorConditions(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool,
    double anchorThermalColumnDepthMeters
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

            const double depthMeters = std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            const std::size_t cellFlatIndex = baseOffset + eastIndex;
            rawEnthalpyAnomalies[cellFlatIndex] = enthalpyAnomalyKelvin;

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
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                0.0f,
                thermodynamicMaterialIndex,
                physicalThermalColumnDepthMeters,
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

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
        anchorSample.temperatureKelvin,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        elapsedSimulationSeconds,
        performanceThreadPool
    );
}

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomainsFromAnchorConditions(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorTemperatureKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool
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
            double temperatureAnomalyKelvin = 0.0;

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
                temperatureAnomalyKelvin += mode.temperatureAmplitudeKelvin * std::sin(temperaturePhase);
            }

            const double depthMeters = std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            const double temperatureKelvin = std::clamp(
                anchorTemperatureKelvin + temperatureAnomalyKelvin,
                planetConfiguration.minimumTemperatureKelvin,
                planetConfiguration.maximumTemperatureKelvin
            );
            const double specificEnthalpy =
                simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, primaryFluidMaterial);
            const auto equilibrium =
                simulation::material::equilibratePhaseFromEnthalpy(specificEnthalpy, primaryFluidMaterial);
            const double mobileFraction =
                simulation::material::computeMobileLiquidFraction(equilibrium.solidFraction);
            const float gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));

            allDomainStates[baseOffset + eastIndex] = GpuSurfaceCellState{
                static_cast<float>(depthMeters),
                static_cast<float>(depthMeters * velocityEastMetersPerSecond * mobileFraction),
                static_cast<float>(depthMeters * velocityNorthMetersPerSecond * mobileFraction),
                static_cast<float>(equilibrium.temperatureKelvin),
                static_cast<float>(depthMeters * specificEnthalpy),
                0.0f,
                0.0f,
                static_cast<float>(equilibrium.solidFraction),
                0.0f,
                gpuMaterialIndex,
                0.0f,
                0.0f,
            };
        }
    });

    // Enforce exact discrete zero-mean sub-grid mass and total enthalpy (sensible + latent) per domain.
    const double targetMeanTemperature = std::clamp(
        anchorTemperatureKelvin,
        planetConfiguration.minimumTemperatureKelvin,
        planetConfiguration.maximumTemperatureKelvin
    );
    const double targetMeanEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(targetMeanTemperature, primaryFluidMaterial);
    const double maximumEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        planetConfiguration.maximumTemperatureKelvin, primaryFluidMaterial
    );

    for (std::uint32_t domainIndex = 0U; domainIndex < gpuSurfaceDomainCount; ++domainIndex) {
        const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain;
        const double referenceDepth = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);

        double depthSum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            depthSum += static_cast<double>(allDomainStates[domainStart + offset].fluidDepthMeters);
        }
        const double meanDepthError =
            (depthSum / static_cast<double>(gpuSurfaceCellsPerDomain)) - referenceDepth;

        double correctedDepthSum = 0.0;
        double correctedEnthalpySum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double oldDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
            const double oldSpecificEnthalpy = static_cast<double>(cell.depthTemperatureProduct) / oldDepth;
            const double velocityEast = static_cast<double>(cell.momentumEastMetersSquaredPerSecond) / oldDepth;
            const double velocityNorth = static_cast<double>(cell.momentumNorthMetersSquaredPerSecond) / oldDepth;
            const double correctedDepth = std::max(referenceDepth * 0.25, oldDepth - meanDepthError);
            cell.fluidDepthMeters = static_cast<float>(correctedDepth);
            cell.momentumEastMetersSquaredPerSecond = static_cast<float>(correctedDepth * velocityEast);
            cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(correctedDepth * velocityNorth);
            cell.depthTemperatureProduct = static_cast<float>(correctedDepth * oldSpecificEnthalpy);
            correctedDepthSum += correctedDepth;
            correctedEnthalpySum += correctedDepth * oldSpecificEnthalpy;
        }

        const double meanEnthalpyError =
            (correctedDepthSum > 0.0) ? ((correctedEnthalpySum / correctedDepthSum) - targetMeanEnthalpy) : 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double depth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
            const double currentSpecificEnthalpy = static_cast<double>(cell.depthTemperatureProduct) / depth;
            const double correctedEnthalpy = std::clamp(
                currentSpecificEnthalpy - meanEnthalpyError,
                planetConfiguration.minimumTemperatureKelvin,
                maximumEnthalpy
            );
            const auto equilibrium =
                simulation::material::equilibratePhaseFromEnthalpy(correctedEnthalpy, primaryFluidMaterial);
            cell.depthTemperatureProduct = static_cast<float>(depth * correctedEnthalpy);
            cell.temperatureKelvin = static_cast<float>(equilibrium.temperatureKelvin);
            cell.solidFraction = static_cast<float>(equilibrium.solidFraction);
            cell.gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));
            if (equilibrium.isRheologicallyLocked) {
                cell.momentumEastMetersSquaredPerSecond = 0.0f;
                cell.momentumNorthMetersSquaredPerSecond = 0.0f;
            }
        }
    }

    return allDomainStates;
}

} // namespace derivean::engine::gpu

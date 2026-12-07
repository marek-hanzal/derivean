// Cohesive multi-domain surface continuum initializer with exact local Delaunay planetary sampling and periodic phase-aware wave harmonics (527 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <queue>
#include <unordered_set>
#include <utility>

namespace derivean::engine::gpu {

namespace {

struct SurfacePlanetDelaunaySample {
    double bedrockElevationMeters = 0.0;
    double fluidDepthMeters = 2000.0;
    double specificEnthalpyEquivalentKelvin = 2250.0;
};

SurfacePlanetDelaunaySample evaluateSurfacePlanetSpatialPatch(
    const SurfacePlanetSpatialPatch& patch,
    double localEastMeters,
    double localNorthMeters
) noexcept {
    const double radius = std::max(patch.planetRadiusMeters, 1.0);
    const double distanceMeters = std::hypot(localEastMeters, localNorthMeters);
    const double theta = distanceMeters / radius;
    const double sinc = (theta > 1.0e-5) ? (std::sin(theta) / theta) : (1.0 - (theta * theta) / 6.0);
    const double px = (localEastMeters / radius) * sinc;
    const double py = (localNorthMeters / radius) * sinc;
    const double pz = std::cos(theta);

    std::uint32_t bestIndex = 0U;
    double bestMinWeight = -1.0e30;
    double bestW0 = 1.0;
    double bestW1 = 0.0;
    double bestW2 = 0.0;

    for (std::uint32_t triIndex = 0U; triIndex < patch.triangleCount; ++triIndex) {
        const auto& tri = patch.triangles[triIndex];
        const double w0 =
            px * static_cast<double>(tri.dualBasis0AndBedrock0[0]) +
            py * static_cast<double>(tri.dualBasis0AndBedrock0[1]) +
            pz * static_cast<double>(tri.dualBasis0AndBedrock0[2]);
        const double w1 =
            px * static_cast<double>(tri.dualBasis1AndBedrock1[0]) +
            py * static_cast<double>(tri.dualBasis1AndBedrock1[1]) +
            pz * static_cast<double>(tri.dualBasis1AndBedrock1[2]);
        const double w2 =
            px * static_cast<double>(tri.dualBasis2AndBedrock2[0]) +
            py * static_cast<double>(tri.dualBasis2AndBedrock2[1]) +
            pz * static_cast<double>(tri.dualBasis2AndBedrock2[2]);
        const double minWeight = std::min(w0, std::min(w1, w2));
        if (minWeight > bestMinWeight) {
            bestMinWeight = minWeight;
            bestIndex = triIndex;
            bestW0 = w0;
            bestW1 = w1;
            bestW2 = w2;
            if (minWeight >= -1.0e-6) {
                break;
            }
        }
    }

    const auto& matched = patch.triangles[bestIndex];
    const double cw0 = std::max(0.0, bestW0);
    const double cw1 = std::max(0.0, bestW1);
    const double cw2 = std::max(0.0, bestW2);
    const double weightSum = cw0 + cw1 + cw2;
    const double invWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;
    const double nw0 = cw0 * invWeightSum;
    const double nw1 = cw1 * invWeightSum;
    const double nw2 = cw2 * invWeightSum;

    const double bedrock =
        nw0 * static_cast<double>(matched.dualBasis0AndBedrock0[3]) +
        nw1 * static_cast<double>(matched.dualBasis1AndBedrock1[3]) +
        nw2 * static_cast<double>(matched.dualBasis2AndBedrock2[3]);
    const double fluidDepth = std::max(
        nw0 * static_cast<double>(matched.fluidDepth012[0]) +
            nw1 * static_cast<double>(matched.fluidDepth012[1]) +
            nw2 * static_cast<double>(matched.fluidDepth012[2]),
        1.0e-3
    );
    const double depthEnthalpy =
        nw0 * (static_cast<double>(matched.depthEnthalpyHigh012[0]) + static_cast<double>(matched.depthEnthalpyLow012[0])) +
        nw1 * (static_cast<double>(matched.depthEnthalpyHigh012[1]) + static_cast<double>(matched.depthEnthalpyLow012[1])) +
        nw2 * (static_cast<double>(matched.depthEnthalpyHigh012[2]) + static_cast<double>(matched.depthEnthalpyLow012[2]));
    return SurfacePlanetDelaunaySample{
        bedrock,
        fluidDepth,
        depthEnthalpy / fluidDepth,
    };
}

} // namespace

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    SurfacePlanetSpatialPatch patch{};
    patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty() ||
        livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.bedrockElevationMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.depthTemperatureProduct.size() < planetGrid.totalCellCount) {
        return patch;
    }

    const auto anchorLocation = simulation::sphere::locateDelaunayBarycentric(planetGrid, surfaceAnchor.anchorDirection);
    const std::uint32_t startTriangleIndex = anchorLocation.triangleIndex;
    if (startTriangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size())) {
        return patch;
    }

    // Best-first BFS outward from the anchor's Delaunay triangle collects the closest <=48 triangles
    // (>150 km coverage radius around Domain 3's 23.2 km half-diagonal on a 110 km SCVT grid, #107).
    using Candidate = std::pair<double, std::uint32_t>;
    std::priority_queue<Candidate> frontier;
    std::unordered_set<std::uint32_t> visited;
    visited.reserve(kMaxSurfacePlanetPatchTriangles * 3U);
    auto pushCandidate = [&](std::uint32_t triangleIndex) {
        if (triangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size())) {
            return;
        }
        if (visited.insert(triangleIndex).second) {
            const double alignment = simulation::math::computeDotProduct(
                planetGrid.triangles[triangleIndex].centroidDirection,
                surfaceAnchor.anchorDirection
            );
            frontier.emplace(alignment, triangleIndex);
        }
    };
    pushCandidate(startTriangleIndex);

    while (!frontier.empty() && patch.triangleCount < kMaxSurfacePlanetPatchTriangles) {
        const std::uint32_t triIndex = frontier.top().second;
        frontier.pop();
        const auto& tri = planetGrid.triangles[triIndex];
        for (const std::uint32_t neighborTri : tri.neighborTriangleIndices) {
            pushCandidate(neighborTri);
        }

        const std::uint32_t i0 = tri.vertexIndices[0];
        const std::uint32_t i1 = tri.vertexIndices[1];
        const std::uint32_t i2 = tri.vertexIndices[2];
        const auto& v0 = planetGrid.cellDirections[i0];
        const auto& v1 = planetGrid.cellDirections[i1];
        const auto& v2 = planetGrid.cellDirections[i2];

        const auto c0 = simulation::math::computeCrossProduct(v1, v2);
        const auto c1 = simulation::math::computeCrossProduct(v2, v0);
        const auto c2 = simulation::math::computeCrossProduct(v0, v1);
        const double det = simulation::math::computeDotProduct(v0, c0);
        if (std::abs(det) < 1.0e-18) {
            continue;
        }
        const double invDet = 1.0 / det;
        const auto projectToAnchorEnu = [&](const simulation::math::Vector3Double& vec, double wVal) {
            const auto scaled = simulation::math::scaleVector(vec, invDet);
            return std::array<float, 4>{
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.eastAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.northAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.upAxis)),
                static_cast<float>(wVal),
            };
        };

        const double h0 = std::max(livePlanetState.fluidDepthMeters[i0], 1.0e-3);
        const double h1 = std::max(livePlanetState.fluidDepthMeters[i1], 1.0e-3);
        const double h2 = std::max(livePlanetState.fluidDepthMeters[i2], 1.0e-3);
        const double ht0 = livePlanetState.depthTemperatureProduct[i0];
        const double ht1 = livePlanetState.depthTemperatureProduct[i1];
        const double ht2 = livePlanetState.depthTemperatureProduct[i2];
        const float ht0Hi = static_cast<float>(ht0);
        const float ht1Hi = static_cast<float>(ht1);
        const float ht2Hi = static_cast<float>(ht2);
        const float ht0Lo = static_cast<float>(ht0 - static_cast<double>(ht0Hi));
        const float ht1Lo = static_cast<float>(ht1 - static_cast<double>(ht1Hi));
        const float ht2Lo = static_cast<float>(ht2 - static_cast<double>(ht2Hi));

        patch.triangles[patch.triangleCount++] = GpuSurfacePlanetDelaunayTriangle{
            projectToAnchorEnu(c0, livePlanetState.bedrockElevationMeters[i0]),
            projectToAnchorEnu(c1, livePlanetState.bedrockElevationMeters[i1]),
            projectToAnchorEnu(c2, livePlanetState.bedrockElevationMeters[i2]),
            std::array<float, 4>{static_cast<float>(h0), static_cast<float>(h1), static_cast<float>(h2), 0.0f},
            std::array<float, 4>{ht0Hi, ht1Hi, ht2Hi, 0.0f},
            std::array<float, 4>{ht0Lo, ht1Lo, ht2Lo, 0.0f},
        };
    }

    patch.hasSpatialSamples = (patch.triangleCount > 0U);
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
    const auto anchorContinuousSample = simulation::planet::samplePlanetContinuousAtDirection(
        planetGrid, planetConfiguration, livePlanetState, surfaceAnchor.anchorDirection
    );
    return buildGpuInitialSurfaceDomainsFromAnchorConditions(
        planetConfiguration,
        anchorContinuousSample.specificEnthalpyEquivalentKelvin,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        elapsedSimulationSeconds,
        performanceThreadPool,
        std::max(anchorContinuousSample.fluidDepthMeters, 1.0e-3),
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
        double wavelengthMeters = 64.0;
        double amplitudeMeters = 0.0;
        double phaseRadians = 0.0;
        double temperatureAmplitudeKelvin = 0.0;
        double temperaturePhaseRadians = 0.0;
        double waveSpeedMetersPerSecond = 0.0;
    };

    // Exact integer harmonics of Domain 0's 64 m span (k = 2*pi/64 * (nE, nN)) guarantee identical
    // zero discrete mean on D0 (64 m), D1 (512 m), D2 (4096 m), and D3 (32768 m) simultaneously,
    // eliminating per-domain meanDepthError vertical box cliffs across domain seams (#108).
    constexpr std::size_t modeCount = 8U;
    constexpr double kDomain0SpanMeters = 64.0;
    constexpr std::array<std::pair<int, int>, modeCount> harmonicIndices = {{
        {1, 0}, {0, 1}, {1, 1}, {2, -1}, {-2, 3}, {4, 3}, {-5, 6}, {9, -7}
    }};
    constexpr std::array<double, modeCount> waveAmplitudesMeters = {
        0.16, 0.14, 0.13, 0.11, 0.095, 0.08, 0.065, 0.045
    };
    constexpr std::array<double, modeCount> temperatureAmplitudesKelvin = {
        34.0, 30.0, 26.0, 22.0, 18.0, 16.0, 14.0, 10.0
    };

    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double twoPi = 2.0 * std::numbers::pi;
    const double fundamentalWaveNumber = twoPi / kDomain0SpanMeters;
    const std::uint64_t seedValue =
        planetConfiguration.randomSeed ^ (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL);

    std::array<CoherentWaveMode, modeCount> waveModes{};
    for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
        const double flipEast =
            (simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 1ULL) >= 0.0) ? 1.0 : -1.0;
        const double flipNorth =
            (simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 4ULL) >= 0.0) ? 1.0 : -1.0;
        const double kEast = fundamentalWaveNumber * static_cast<double>(harmonicIndices[modeIndex].first) * flipEast;
        const double kNorth = fundamentalWaveNumber * static_cast<double>(harmonicIndices[modeIndex].second) * flipNorth;
        const double waveNumber = std::hypot(kEast, kNorth);
        const double wavelength = twoPi / std::max(waveNumber, 1.0e-9);
        const double airyAngularFrequency = std::sqrt(gravity * waveNumber);
        waveModes[modeIndex] = CoherentWaveMode{
            kEast,
            kNorth,
            wavelength,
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
    const double fallbackAnchorEnthalpy = std::clamp(
        anchorSpecificEnthalpyEquivalentKelvin,
        effectiveFloorEnthalpy,
        maximumEnthalpy
    );
    const float thermodynamicMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(primaryFluidMaterial));
    const float fallbackThermalColumnDepthMeters = static_cast<float>(std::max(
        (anchorThermalColumnDepthMeters > 0.0) ? anchorThermalColumnDepthMeters : planetConfiguration.referenceFluidDepthMeters,
        1.0e-3
    ));
    const double thermalAnomalyScale =
        (planetConfiguration.initialTemperatureAnomalyKelvin > 0.0)
            ? (planetConfiguration.initialTemperatureAnomalyKelvin / 250.0)
            : 0.0;
    const bool useSpatialPatch = (spatialPatch != nullptr && spatialPatch->hasSpatialSamples);

    // Keep the authoritative planetary specific enthalpy separate from sub-grid wave anomalies so
    // zero-mean wave normalization never shifts or attenuates real planetary gradients/hotspots (#107).
    std::vector<double> planetBaseEnthalpies(gpuSurfaceTotalCellCount, fallbackAnchorEnthalpy);
    std::vector<double> rawWaveEnthalpyAnomalies(gpuSurfaceTotalCellCount, 0.0);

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

            double cellBedrockElevationMeters = 0.0;
            float cellThermalColumnDepthMeters = fallbackThermalColumnDepthMeters;
            double cellPlanetEnthalpy = fallbackAnchorEnthalpy;
            if (useSpatialPatch) {
                const SurfacePlanetDelaunaySample planetSample =
                    evaluateSurfacePlanetSpatialPatch(*spatialPatch, centerEastMeters, centerNorthMeters);
                cellBedrockElevationMeters = planetSample.bedrockElevationMeters;
                cellThermalColumnDepthMeters = static_cast<float>(std::max(planetSample.fluidDepthMeters, 1.0e-3));
                cellPlanetEnthalpy = std::clamp(
                    planetSample.specificEnthalpyEquivalentKelvin,
                    effectiveFloorEnthalpy,
                    maximumEnthalpy
                );
            }

            // Dynamic capillary/gravity ocean waves exist only on mobile liquid columns (zero on frozen
            // solid crust so traveling away from a solid landing site never leaves a frozen wave box, #108).
            const auto basePhaseEquilibrium =
                simulation::material::equilibratePhaseFromEnthalpy(cellPlanetEnthalpy, primaryFluidMaterial);
            const double localWaveMobileScale =
                simulation::material::computeMobileLiquidFraction(basePhaseEquilibrium.solidFraction);
            // Smoothly taper outer D2 (1740..2048 m) to zero so D2 meets D3 (0 m sub-grid wave) seamlessly.
            double outerSeamTaper = 1.0;
            if (domainIndex == 2U) {
                const double edgeFrac = std::max(std::abs(centerEastMeters), std::abs(centerNorthMeters)) / halfSpanMeters;
                if (edgeFrac > 0.85) {
                    const double t = std::clamp((edgeFrac - 0.85) / 0.15, 0.0, 1.0);
                    outerSeamTaper = 0.5 * (1.0 + std::cos(t * std::numbers::pi));
                }
            }
            const double effectiveWaveScale = localWaveMobileScale * outerSeamTaper;

            double surfaceElevationAnomalyMeters = 0.0;
            double velocityEastMetersPerSecond = 0.0;
            double velocityNorthMetersPerSecond = 0.0;
            double enthalpyAnomalyKelvin = 0.0;

            for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
                const CoherentWaveMode& mode = waveModes[modeIndex];
                if (mode.wavelengthMeters < minimumResolvableWavelength) {
                    continue;
                }
                const double phase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds +
                    mode.phaseRadians;
                const double waveContributionMeters = mode.amplitudeMeters * effectiveWaveScale * std::cos(phase);
                surfaceElevationAnomalyMeters += waveContributionMeters;

                const double waveNumberMagnitude = std::hypot(
                    mode.waveVectorEastRadiansPerMeter,
                    mode.waveVectorNorthRadiansPerMeter
                );
                const double orbitalSpeed = waveContributionMeters * mode.waveSpeedMetersPerSecond;
                velocityEastMetersPerSecond += orbitalSpeed * (mode.waveVectorEastRadiansPerMeter / waveNumberMagnitude);
                velocityNorthMetersPerSecond += orbitalSpeed * (mode.waveVectorNorthRadiansPerMeter / waveNumberMagnitude);

                const double temperaturePhase =
                    mode.waveVectorEastRadiansPerMeter * centerEastMeters +
                    mode.waveVectorNorthRadiansPerMeter * centerNorthMeters -
                    mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds * 0.25 +
                    mode.temperaturePhaseRadians;
                enthalpyAnomalyKelvin +=
                    mode.temperatureAmplitudeKelvin * thermalAnomalyScale * effectiveWaveScale * std::sin(temperaturePhase);
            }

            const double depthMeters = std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            const std::size_t cellFlatIndex = baseOffset + eastIndex;
            planetBaseEnthalpies[cellFlatIndex] = cellPlanetEnthalpy;
            rawWaveEnthalpyAnomalies[cellFlatIndex] = enthalpyAnomalyKelvin;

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

    // Enforce exact discrete zero-mean sub-grid mass and sub-grid thermal wave fluctuation per domain
    // without distorting or clipping the authoritative planetary enthalpy field (#78, #107).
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
        double weightedWaveAnomalySum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double oldDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
            const double correctedDepth = std::max(referenceDepth * 0.25, oldDepth - meanDepthError);
            cell.fluidDepthMeters = static_cast<float>(correctedDepth);
            const double storedDepth = static_cast<double>(cell.fluidDepthMeters);
            correctedDepthSum += storedDepth;
            weightedWaveAnomalySum += storedDepth * rawWaveEnthalpyAnomalies[domainStart + offset];
        }

        const double meanWaveAnomaly = (correctedDepthSum > 0.0) ? (weightedWaveAnomalySum / correctedDepthSum) : 0.0;
        double boundedWaveScale = 1.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            const double baseEnthalpy = planetBaseEnthalpies[domainStart + offset];
            const double cellAnomalyFloor =
                (baseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
            const double centeredWaveDelta = rawWaveEnthalpyAnomalies[domainStart + offset] - meanWaveAnomaly;
            if (centeredWaveDelta > 1.0e-12) {
                boundedWaveScale = std::min(boundedWaveScale, std::max(0.0, maximumEnthalpy - baseEnthalpy) / centeredWaveDelta);
            } else if (centeredWaveDelta < -1.0e-12) {
                boundedWaveScale = std::min(boundedWaveScale, std::max(0.0, baseEnthalpy - cellAnomalyFloor) / (-centeredWaveDelta));
            }
        }

        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double storedDepth = static_cast<double>(cell.fluidDepthMeters);
            const double velocityEast = static_cast<double>(cell.momentumEastMetersSquaredPerSecond);
            const double velocityNorth = static_cast<double>(cell.momentumNorthMetersSquaredPerSecond);
            const double baseEnthalpy = planetBaseEnthalpies[domainStart + offset];
            const double cellAnomalyFloor =
                (baseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
            const double centeredWaveDelta = rawWaveEnthalpyAnomalies[domainStart + offset] - meanWaveAnomaly;
            const double correctedEnthalpy = std::clamp(
                baseEnthalpy + boundedWaveScale * centeredWaveDelta,
                cellAnomalyFloor,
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
            // Preserve each cell's spatially sampled planetary thermalColumnDepthMeters (#107).
            cell.temperatureKelvin = static_cast<float>(equilibrium.temperatureKelvin);
            cell.solidFraction = static_cast<float>(equilibrium.solidFraction);
            cell.gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));
        }
    });

    return allDomainStates;
}

} // namespace derivean::engine::gpu

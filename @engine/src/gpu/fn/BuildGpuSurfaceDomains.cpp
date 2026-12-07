// Cohesive multi-domain surface continuum initializer with exact local Delaunay planetary sampling, epoch-deduplicated vertex snapshots, zero-volume odd-symmetric Airy swells, and sphere-anchored crust relief (881 lines).
#include "gpu/fn/BuildGpuInitialBuffers.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "interior/fn/InteriorProperties.hpp"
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
    double chemicalCrustThicknessMeters = 0.0;
    double crustFelsicFraction = 0.0;
};

SurfacePlanetDelaunaySample evaluateSurfacePlanetSpatialPatch(
    const SurfacePlanetSpatialPatch& patch,
    double localEastMeters,
    double localNorthMeters,
    std::uint32_t& hintTriangleIndex
) noexcept {
    const double radius = std::max(patch.planetRadiusMeters, 1.0);
    const double distanceMeters = std::sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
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

    bool foundExactHint = false;
    if (hintTriangleIndex < patch.triangleCount) {
        const auto& tri = patch.triangles[hintTriangleIndex];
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
        bestMinWeight = minWeight;
        bestIndex = hintTriangleIndex;
        bestW0 = w0;
        bestW1 = w1;
        bestW2 = w2;
        if (minWeight >= 0.0) {
            foundExactHint = true;
        }
    }

    if (!foundExactHint) {
        for (std::uint32_t triIndex = 0U; triIndex < patch.triangleCount; ++triIndex) {
            if (triIndex == hintTriangleIndex) {
                continue;
            }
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
        hintTriangleIndex = bestIndex;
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
    const double chemicalCrust =
        nw0 * static_cast<double>(matched.chemicalCrust012AndBasaltSlot[0]) +
        nw1 * static_cast<double>(matched.chemicalCrust012AndBasaltSlot[1]) +
        nw2 * static_cast<double>(matched.chemicalCrust012AndBasaltSlot[2]);
    const double felsicFraction =
        nw0 * static_cast<double>(matched.felsicFraction012AndGraniteSlot[0]) +
        nw1 * static_cast<double>(matched.felsicFraction012AndGraniteSlot[1]) +
        nw2 * static_cast<double>(matched.felsicFraction012AndGraniteSlot[2]);
    return SurfacePlanetDelaunaySample{
        bedrock,
        fluidDepth,
        depthEnthalpy / fluidDepth,
        chemicalCrust,
        felsicFraction,
    };
}

CompactPlanetCellSnapshot readLivePlanetCellSnapshot(
    const simulation::planet::PlanetState& livePlanetState,
    std::uint32_t totalCellCount,
    std::uint32_t cellIndex
) noexcept {
    const double fluidDepth = std::max(livePlanetState.fluidDepthMeters[cellIndex], 1.0e-3);
    const double depthEnthalpy = livePlanetState.depthTemperatureProduct[cellIndex];
    const float htHi = static_cast<float>(depthEnthalpy);
    const float htLo = static_cast<float>(depthEnthalpy - static_cast<double>(htHi));
    const bool hasChemCrust = livePlanetState.chemicalCrustThicknessMeters.size() >= totalCellCount;
    const bool hasFelsic = livePlanetState.crustFelsicFraction.size() >= totalCellCount;
    return CompactPlanetCellSnapshot{
        static_cast<float>(livePlanetState.bedrockElevationMeters[cellIndex]),
        static_cast<float>(fluidDepth),
        htHi,
        htLo,
        hasChemCrust ? static_cast<float>(livePlanetState.chemicalCrustThicknessMeters[cellIndex]) : 0.0f,
        hasFelsic ? static_cast<float>(livePlanetState.crustFelsicFraction[cellIndex]) : 0.0f,
    };
}

template <typename ResolveVertexFn>
SurfacePlanetSpatialPatch buildSurfacePlanetSpatialPatchWithResolver(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    ResolveVertexFn&& resolveVertex
) {
    SurfacePlanetSpatialPatch patch{};
    patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty()) {
        return patch;
    }

    const auto anchorLocation = simulation::sphere::locateDelaunayBarycentric(planetGrid, surfaceAnchor.anchorDirection);
    const std::uint32_t startTriangleIndex = anchorLocation.triangleIndex;
    if (startTriangleIndex >= static_cast<std::uint32_t>(planetGrid.triangles.size())) {
        return patch;
    }

    const bool differentiationActive =
        planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat &&
        planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy;
    const float basaltSlot = differentiationActive
        ? static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
              simulation::interior::resolveDifferentiatedCrustLithology(primaryFluidMaterial, 500.0, 0.50)
          ))
        : -1.0f;
    const float graniteSlot = differentiationActive
        ? static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
              simulation::interior::resolveDifferentiatedCrustLithology(primaryFluidMaterial, 2500.0, 0.80)
          ))
        : -1.0f;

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
        const auto projectToAnchorEnu = [&](const simulation::math::Vector3Double& vec, float wVal) {
            const auto scaled = simulation::math::scaleVector(vec, invDet);
            return std::array<float, 4>{
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.eastAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.northAxis)),
                static_cast<float>(simulation::math::computeDotProduct(scaled, surfaceAnchor.upAxis)),
                wVal,
            };
        };

        const CompactPlanetCellSnapshot s0 = resolveVertex(i0);
        const CompactPlanetCellSnapshot s1 = resolveVertex(i1);
        const CompactPlanetCellSnapshot s2 = resolveVertex(i2);
        patch.triangles[patch.triangleCount++] = GpuSurfacePlanetDelaunayTriangle{
            projectToAnchorEnu(c0, s0.bedrockElevationMeters),
            projectToAnchorEnu(c1, s1.bedrockElevationMeters),
            projectToAnchorEnu(c2, s2.bedrockElevationMeters),
            std::array<float, 4>{s0.fluidDepthMeters, s1.fluidDepthMeters, s2.fluidDepthMeters, 0.0f},
            std::array<float, 4>{s0.depthEnthalpyHigh, s1.depthEnthalpyHigh, s2.depthEnthalpyHigh, 0.0f},
            std::array<float, 4>{s0.depthEnthalpyLow, s1.depthEnthalpyLow, s2.depthEnthalpyLow, 0.0f},
            std::array<float, 4>{
                s0.chemicalCrustThicknessMeters,
                s1.chemicalCrustThicknessMeters,
                s2.chemicalCrustThicknessMeters,
                basaltSlot,
            },
            std::array<float, 4>{
                s0.crustFelsicFraction,
                s1.crustFelsicFraction,
                s2.crustFelsicFraction,
                graniteSlot,
            },
        };
    }

    patch.hasSpatialSamples = (patch.triangleCount > 0U);
    return patch;
}

} // namespace

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept {
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty() ||
        livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.bedrockElevationMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.depthTemperatureProduct.size() < planetGrid.totalCellCount) {
        SurfacePlanetSpatialPatch patch{};
        patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
        patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
        return patch;
    }
    return buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) noexcept {
            return readLivePlanetCellSnapshot(livePlanetState, planetGrid.totalCellCount, cellIndex);
        }
    );
}

SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatchAndCaptureVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& outVertexSnapshots
) {
    if (planetGrid.totalCellCount == 0U || planetGrid.triangles.empty() ||
        livePlanetState.fluidDepthMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.bedrockElevationMeters.size() < planetGrid.totalCellCount ||
        livePlanetState.depthTemperatureProduct.size() < planetGrid.totalCellCount) {
        SurfacePlanetSpatialPatch patch{};
        patch.planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
        patch.referenceFluidDepthMeters = std::max(planetConfiguration.referenceFluidDepthMeters, 1.0e-3);
        return patch;
    }
    return buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        livePlanetState.primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) {
            const CompactPlanetCellSnapshot snapshot =
                readLivePlanetCellSnapshot(livePlanetState, planetGrid.totalCellCount, cellIndex);
            outVertexSnapshots.try_emplace(makePlanetCellSnapshotKey(planetSnapshotEpoch, cellIndex), snapshot);
            return snapshot;
        }
    );
}

SurfacePlanetSpatialPatch reconstructSurfacePlanetSpatialPatchFromSnapshots(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    const std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& vertexSnapshots
) noexcept {
    bool allVerticesFound = true;
    SurfacePlanetSpatialPatch patch = buildSurfacePlanetSpatialPatchWithResolver(
        planetGrid,
        planetConfiguration,
        primaryFluidMaterial,
        surfaceAnchor,
        [&](std::uint32_t cellIndex) noexcept {
            const auto found = vertexSnapshots.find(makePlanetCellSnapshotKey(planetSnapshotEpoch, cellIndex));
            if (found != vertexSnapshots.end()) {
                return found->second;
            }
            allVerticesFound = false;
            return CompactPlanetCellSnapshot{};
        }
    );
    if (!allVerticesFound) {
        patch.hasSpatialSamples = false;
        patch.triangleCount = 0U;
    }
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
    std::vector<GpuSurfaceCellState> allDomainStates;
    buildGpuInitialSurfaceDomainsFromAnchorConditionsInto(
        planetConfiguration,
        anchorSpecificEnthalpyEquivalentKelvin,
        primaryFluidMaterial,
        surfaceAnchor,
        elapsedSimulationSeconds,
        performanceThreadPool,
        allDomainStates,
        anchorThermalColumnDepthMeters,
        spatialPatch
    );
    return allDomainStates;
}

void buildGpuInitialSurfaceDomainsFromAnchorConditionsInto(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool,
    std::vector<GpuSurfaceCellState>& allDomainStates,
    double anchorThermalColumnDepthMeters,
    const SurfacePlanetSpatialPatch* spatialPatch
) {
    allDomainStates.resize(gpuSurfaceTotalCellCount);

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

    // Multi-scale coherent ocean swells (fluidDepth, bounded safely inside D0's 4 m reference depth)
    // and frozen volcanic crust ridges (bedrockElevation, emerging on solidified crust so the cooled
    // planet is rugged rolling volcanic terrain rather than a flat mirror).
    constexpr std::size_t modeCount = 12U;
    constexpr std::array<double, modeCount> modeWavelengthsMeters = {
        1600.0, 960.0, 540.0, 310.0, 180.0, 105.0,
        64.0, 42.0, 28.0, 19.0, 13.0, 8.5
    };
    // Sum of wave amplitudes = 1.80 m (< 3.0 m floor on D0's 4.0 m reference depth -> zero clamping seams!).
    constexpr std::array<double, modeCount> modeAmplitudesMeters = {
        0.34, 0.28, 0.24, 0.20, 0.17, 0.14,
        0.12, 0.095, 0.075, 0.060, 0.045, 0.035
    };
    constexpr std::array<double, modeCount> temperatureAmplitudesKelvin = {
        32.0, 26.0, 22.0, 18.0, 15.0, 12.0,
        10.0, 8.0, 6.0, 5.0, 4.0, 3.0
    };

    const double gravity = planetConfiguration.surfaceGravityMetersPerSecondSquared;
    const double twoPi = 2.0 * std::numbers::pi;
    // Keep wave sum <= 1.80 m so D0's 4.0 m fluid depth never clamps across domain seams.
    const double reliefAmplitudeScale = (planetConfiguration.initialWaveAmplitudeMeters > 0.0) ? 1.0 : 0.0;
    const std::uint64_t seedValue =
        planetConfiguration.randomSeed ^ (static_cast<std::uint64_t>(surfaceAnchor.hostingPlanetCellIndex) * 0x9E3779B97F4A7C15ULL);

    std::array<CoherentWaveMode, modeCount> waveModes{};
    for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
        const double azimuth =
            (simulation::math::sampleDeterministicSignedUnit(seedValue, modeIndex * 8ULL + 1ULL) + 1.0) * std::numbers::pi;
        const double wavelength = modeWavelengthsMeters[modeIndex];
        const double waveNumber = twoPi / wavelength;
        const double kEast = waveNumber * std::cos(azimuth);
        const double kNorth = waveNumber * std::sin(azimuth);
        const double airyAngularFrequency = std::sqrt(gravity * waveNumber);
        waveModes[modeIndex] = CoherentWaveMode{
            kEast,
            kNorth,
            wavelength,
            modeAmplitudesMeters[modeIndex] * reliefAmplitudeScale,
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
    const GpuCrustReliefParams crustReliefParams =
        buildSurfaceCrustReliefParams(planetConfiguration, surfaceAnchor);
    const double planetRadiusMeters = std::max(planetConfiguration.planetRadiusMeters, 1.0);
    const bool differentiationActive =
        planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat &&
        planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy;

    // Reuse per-calling-thread scratch buffers across surface transitions to avoid 24-32 MB of
    // per-transition OS page faults during evicted-region replay startup (#111).
    // Bind explicit non-static local references before passing into worker-thread lambdas so
    // worker threads read the calling thread's allocated storage rather than their own empty TLS.
    struct SurfaceInitScratchBuffers {
        std::vector<double> planetBaseEnthalpies;
        std::vector<double> rawWaveEnthalpyAnomalies;
        std::vector<double> cellMobileScales;
        std::vector<float> planetSampledChemicalCrust;
        std::vector<float> planetSampledFelsicFraction;
    };
    thread_local SurfaceInitScratchBuffers tlsScratch;
    auto& planetBaseEnthalpies = tlsScratch.planetBaseEnthalpies;
    auto& rawWaveEnthalpyAnomalies = tlsScratch.rawWaveEnthalpyAnomalies;
    auto& cellMobileScales = tlsScratch.cellMobileScales;
    auto& planetSampledChemicalCrust = tlsScratch.planetSampledChemicalCrust;
    auto& planetSampledFelsicFraction = tlsScratch.planetSampledFelsicFraction;
    planetBaseEnthalpies.resize(gpuSurfaceTotalCellCount);
    rawWaveEnthalpyAnomalies.resize(gpuSurfaceTotalCellCount);
    cellMobileScales.resize(gpuSurfaceTotalCellCount);
    if (differentiationActive) {
        planetSampledChemicalCrust.resize(gpuSurfaceTotalCellCount);
        planetSampledFelsicFraction.resize(gpuSurfaceTotalCellCount);
    }

    const std::uint32_t totalRowWorkItems = gpuSurfaceDomainCount * gpuSurfaceDomainDimension;
    // Pass 1: Authoritative Delaunay planetary state + global sphere-anchored frozen crust relief (#108).
    performanceThreadPool.executeParallelFor(totalRowWorkItems, [&](std::uint32_t rowWorkIndex) {
        const std::uint32_t domainIndex = rowWorkIndex / gpuSurfaceDomainDimension;
        const std::uint32_t northIndex = rowWorkIndex % gpuSurfaceDomainDimension;

        const double cellSpacingMeters = static_cast<double>(gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double referenceDepthMeters = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
        const double halfSpanMeters = 0.5 * static_cast<double>(gpuSurfaceDomainDimension) * cellSpacingMeters;

        const double centerNorthMeters = (static_cast<double>(northIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
        const std::size_t baseOffset =
            static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain +
            static_cast<std::size_t>(northIndex) * gpuSurfaceDomainDimension;

        std::uint32_t hintTriangleIndex = 0U;
        for (std::uint32_t eastIndex = 0; eastIndex < gpuSurfaceDomainDimension; ++eastIndex) {
            const double centerEastMeters = (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;

            double cellBedrockElevationMeters = 0.0;
            float cellThermalColumnDepthMeters = fallbackThermalColumnDepthMeters;
            double cellPlanetEnthalpy = fallbackAnchorEnthalpy;
            double cellChemicalCrustMeters = 0.0;
            double cellFelsicFraction = 0.0;
            if (useSpatialPatch) {
                const SurfacePlanetDelaunaySample planetSample = evaluateSurfacePlanetSpatialPatch(
                    *spatialPatch, centerEastMeters, centerNorthMeters, hintTriangleIndex
                );
                cellBedrockElevationMeters = planetSample.bedrockElevationMeters;
                cellThermalColumnDepthMeters = static_cast<float>(std::max(planetSample.fluidDepthMeters, 1.0e-3));
                cellPlanetEnthalpy = std::clamp(
                    planetSample.specificEnthalpyEquivalentKelvin,
                    effectiveFloorEnthalpy,
                    maximumEnthalpy
                );
                cellChemicalCrustMeters = planetSample.chemicalCrustThicknessMeters;
                cellFelsicFraction = planetSample.crustFelsicFraction;
            }

            const auto basePhaseEquilibrium =
                simulation::material::equilibratePhaseFromEnthalpy(cellPlanetEnthalpy, primaryFluidMaterial);
            const double localWaveMobileScale =
                simulation::material::computeMobileLiquidFraction(basePhaseEquilibrium.solidFraction);
            const double crustMaturityScale =
                differentiationActive ? std::clamp(cellChemicalCrustMeters / 200.0, 0.0, 1.0) : 0.0;
            const double solidCrustReliefScale = (1.0 - localWaveMobileScale) * crustMaturityScale;
            if (solidCrustReliefScale > 0.0) {
                cellBedrockElevationMeters += solidCrustReliefScale * evaluateSurfaceCrustReliefMeters(
                    crustReliefParams,
                    centerEastMeters,
                    centerNorthMeters,
                    planetRadiusMeters
                );
            }

            const std::size_t cellFlatIndex = baseOffset + eastIndex;
            planetBaseEnthalpies[cellFlatIndex] = cellPlanetEnthalpy;
            rawWaveEnthalpyAnomalies[cellFlatIndex] = 0.0;
            cellMobileScales[cellFlatIndex] = localWaveMobileScale;
            if (differentiationActive) {
                planetSampledChemicalCrust[cellFlatIndex] = static_cast<float>(cellChemicalCrustMeters);
                planetSampledFelsicFraction[cellFlatIndex] = static_cast<float>(cellFelsicFraction);
            }

            allDomainStates[cellFlatIndex] = GpuSurfaceCellState{
                static_cast<float>(referenceDepthMeters),
                0.0f,
                0.0f,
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

    // Precompute loop-invariant temporal trig and wave direction cosines once before Pass 2 (#111).
    struct PrecomputedWaveMode {
        double kEast = 0.0;
        double kNorth = 0.0;
        double amplitudeMeters = 0.0;
        double cosTemporal = 1.0;
        double sinTemporal = 0.0;
        double dirE = 0.0;
        double dirN = 0.0;
        double waveSpeedMetersPerSecond = 0.0;
        double scaledTempAmplitude = 0.0;
        double cosTempAngle = 1.0;
        double sinTempAngle = 0.0;
        std::uint8_t bandKind = 0U; // 0 = D3, 1 = D2, 2 = D1
    };
    std::array<PrecomputedWaveMode, modeCount> precomputedModes{};
    for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
        const CoherentWaveMode& mode = waveModes[modeIndex];
        const double temporalAngle = mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds + mode.phaseRadians;
        const double tempAngle =
            mode.waveSpeedMetersPerSecond * elapsedSimulationSeconds * 0.25 + mode.temperaturePhaseRadians;
        const double waveNumberMagnitude = std::hypot(
            mode.waveVectorEastRadiansPerMeter,
            mode.waveVectorNorthRadiansPerMeter
        );
        const double invK = (waveNumberMagnitude > 1.0e-12) ? (1.0 / waveNumberMagnitude) : 0.0;
        std::uint8_t bandKind = 0U;
        if (mode.wavelengthMeters < 48.0) {
            bandKind = 2U;
        } else if (mode.wavelengthMeters < 400.0) {
            bandKind = 1U;
        }
        precomputedModes[modeIndex] = PrecomputedWaveMode{
            mode.waveVectorEastRadiansPerMeter,
            mode.waveVectorNorthRadiansPerMeter,
            mode.amplitudeMeters,
            std::cos(temporalAngle),
            std::sin(temporalAngle),
            mode.waveVectorEastRadiansPerMeter * invK,
            mode.waveVectorNorthRadiansPerMeter * invK,
            mode.waveSpeedMetersPerSecond,
            mode.temperatureAmplitudeKelvin * thermalAnomalyScale,
            std::cos(tempAngle),
            std::sin(tempAngle),
            bandKind,
        };
    }

    // Pass 2: Exact zero-integrated-volume odd-symmetric molten ocean swells (0.000 m^3 volume drift across
    // D0, D1\D0, D2\D1, D3\D2 and 0.000 m vertical step at every domain seam, #108).
    performanceThreadPool.executeParallelFor(totalRowWorkItems, [&](std::uint32_t rowWorkIndex) {
        const std::uint32_t domainIndex = rowWorkIndex / gpuSurfaceDomainDimension;
        const std::uint32_t northIndex = rowWorkIndex % gpuSurfaceDomainDimension;

        const double cellSpacingMeters = static_cast<double>(gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double referenceDepthMeters = static_cast<double>(gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
        const double halfSpanMeters = 0.5 * static_cast<double>(gpuSurfaceDomainDimension) * cellSpacingMeters;

        const double centerNorthMeters = (static_cast<double>(northIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
        const std::size_t domainOffset = static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain;
        const std::size_t baseOffset = domainOffset + static_cast<std::size_t>(northIndex) * gpuSurfaceDomainDimension;
        const std::uint32_t mirrorNorthIndex = (gpuSurfaceDomainDimension - 1U) - northIndex;
        const std::size_t mirrorRowOffset =
            domainOffset + static_cast<std::size_t>(mirrorNorthIndex) * gpuSurfaceDomainDimension;

        const auto smoothCosineTaper = [&](double r, double startMeters, double endMeters) noexcept -> double {
            if (r <= startMeters) return 1.0;
            if (r >= endMeters) return 0.0;
            const double t = (r - startMeters) / (endMeters - startMeters);
            return 0.5 * (1.0 + std::cos(t * std::numbers::pi));
        };

        for (std::uint32_t eastIndex = 0; eastIndex < gpuSurfaceDomainDimension; ++eastIndex) {
            const std::size_t cellFlatIndex = baseOffset + eastIndex;
            const std::uint32_t mirrorEastIndex = (gpuSurfaceDomainDimension - 1U) - eastIndex;
            const double localWaveMobileScale = cellMobileScales[cellFlatIndex];
            const double symmetricMobileScale =
                std::min(localWaveMobileScale, cellMobileScales[mirrorRowOffset + mirrorEastIndex]);
            if (symmetricMobileScale <= 0.0 && localWaveMobileScale <= 0.0) {
                continue;
            }

            const double centerEastMeters = (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters - halfSpanMeters;
            const double radialMaxMeters = std::max(std::abs(centerEastMeters), std::abs(centerNorthMeters));
            const double bandD3Taper = smoothCosineTaper(radialMaxMeters, 11000.0, 15500.0);
            const double bandD2Taper = (domainIndex < 3U) ? smoothCosineTaper(radialMaxMeters, 1450.0, 1950.0) : 0.0;
            const double bandD1Taper = (domainIndex < 2U) ? smoothCosineTaper(radialMaxMeters, 175.0, 240.0) : 0.0;

            double surfaceElevationAnomalyMeters = 0.0;
            double velocityEastMetersPerSecond = 0.0;
            double velocityNorthMetersPerSecond = 0.0;
            double enthalpyAnomalyKelvin = 0.0;

            for (std::size_t modeIndex = 0; modeIndex < modeCount; ++modeIndex) {
                const PrecomputedWaveMode& mode = precomputedModes[modeIndex];
                if (mode.amplitudeMeters <= 0.0) {
                    continue;
                }
                double modeSupportWeight = bandD3Taper;
                if (mode.bandKind == 2U) {
                    if (domainIndex >= 2U) continue;
                    modeSupportWeight = bandD1Taper;
                } else if (mode.bandKind == 1U) {
                    if (domainIndex >= 3U) continue;
                    modeSupportWeight = bandD2Taper;
                }
                if (modeSupportWeight <= 0.0) {
                    continue;
                }

                // Exact point-antisymmetric pair sin(k . x) and sin(k_perp . x) weighted by symmetric
                // band taper and symmetricMobileScale guarantees exact 0.000 m^3 integrated volume on every
                // domain and every non-overlapping ring while maintaining constant RMS wave amplitude.
                const double spatialDot = mode.kEast * centerEastMeters + mode.kNorth * centerNorthMeters;
                const double spatialDotPerp = -mode.kNorth * centerEastMeters + mode.kEast * centerNorthMeters;
                const double sinSpatial = std::sin(spatialDot);
                const double sinSpatialPerp = std::sin(spatialDotPerp);
                const double ampWeight = mode.amplitudeMeters * modeSupportWeight * symmetricMobileScale;
                const double compA = ampWeight * mode.cosTemporal * sinSpatial;
                const double compB = ampWeight * mode.sinTemporal * sinSpatialPerp;
                surfaceElevationAnomalyMeters += compA + compB;

                if (localWaveMobileScale > 0.0) {
                    const double orbitalScale = localWaveMobileScale * mode.waveSpeedMetersPerSecond;
                    velocityEastMetersPerSecond += orbitalScale * (compA * mode.dirE - compB * mode.dirN);
                    velocityNorthMetersPerSecond += orbitalScale * (compA * mode.dirN + compB * mode.dirE);
                    enthalpyAnomalyKelvin +=
                        mode.scaledTempAmplitude * localWaveMobileScale * modeSupportWeight *
                        (mode.cosTempAngle * sinSpatial + mode.sinTempAngle * sinSpatialPerp);
                }
            }

            const double depthMeters =
                std::max(referenceDepthMeters * 0.25, referenceDepthMeters + surfaceElevationAnomalyMeters);
            GpuSurfaceCellState& cell = allDomainStates[cellFlatIndex];
            cell.fluidDepthMeters = static_cast<float>(depthMeters);
            cell.momentumEastMetersSquaredPerSecond = static_cast<float>(velocityEastMetersPerSecond);
            cell.momentumNorthMetersSquaredPerSecond = static_cast<float>(velocityNorthMetersPerSecond);
            rawWaveEnthalpyAnomalies[cellFlatIndex] = enthalpyAnomalyKelvin;
        }
    });

    // Center sub-grid thermal wave fluctuation per domain without independently shifting domain heights
    // (independent per-domain meanDepthError subtraction previously created vertical box-cliffs at seams).
    std::array<double, gpuSurfaceDomainCount> domainMeanWaveAnomalies{};
    std::array<double, gpuSurfaceDomainCount> domainBoundedWaveScales{};
    performanceThreadPool.executeParallelFor(gpuSurfaceDomainCount, [&](std::uint32_t domainIndex) {
        const std::size_t domainStart = static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain;

        double correctedDepthSum = 0.0;
        double weightedWaveAnomalySum = 0.0;
        for (std::size_t offset = 0U; offset < gpuSurfaceCellsPerDomain; ++offset) {
            const GpuSurfaceCellState& cell = allDomainStates[domainStart + offset];
            const double storedDepth = std::max(static_cast<double>(cell.fluidDepthMeters), 0.05);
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
        domainMeanWaveAnomalies[domainIndex] = meanWaveAnomaly;
        domainBoundedWaveScales[domainIndex] = boundedWaveScale;
    });

    // Final per-row phase equilibration write parallelized across all P-cores (#111).
    performanceThreadPool.executeParallelFor(totalRowWorkItems, [&](std::uint32_t rowWorkIndex) {
        const std::uint32_t domainIndex = rowWorkIndex / gpuSurfaceDomainDimension;
        const std::uint32_t northIndex = rowWorkIndex % gpuSurfaceDomainDimension;
        const std::size_t rowStart =
            static_cast<std::size_t>(domainIndex) * gpuSurfaceCellsPerDomain +
            static_cast<std::size_t>(northIndex) * gpuSurfaceDomainDimension;
        const double meanWaveAnomaly = domainMeanWaveAnomalies[domainIndex];
        const double boundedWaveScale = domainBoundedWaveScales[domainIndex];

        for (std::uint32_t eastIndex = 0U; eastIndex < gpuSurfaceDomainDimension; ++eastIndex) {
            const std::size_t cellIndex = rowStart + eastIndex;
            GpuSurfaceCellState& cell = allDomainStates[cellIndex];
            const double storedDepth = static_cast<double>(cell.fluidDepthMeters);
            const double velocityEast = static_cast<double>(cell.momentumEastMetersSquaredPerSecond);
            const double velocityNorth = static_cast<double>(cell.momentumNorthMetersSquaredPerSecond);
            const double baseEnthalpy = planetBaseEnthalpies[cellIndex];
            const double cellAnomalyFloor =
                (baseEnthalpy >= initMinimumEnthalpy) ? initMinimumEnthalpy : effectiveFloorEnthalpy;
            const double centeredWaveDelta = rawWaveEnthalpyAnomalies[cellIndex] - meanWaveAnomaly;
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
            auto resolvedSolidMaterial = equilibrium.effectiveMaterialIdentifier;
            if (equilibrium.isRheologicallyLocked && differentiationActive) {
                resolvedSolidMaterial = simulation::interior::resolveDifferentiatedCrustLithology(
                    primaryFluidMaterial,
                    static_cast<double>(planetSampledChemicalCrust[cellIndex]),
                    static_cast<double>(planetSampledFelsicFraction[cellIndex])
                );
            }
            cell.gpuMaterialIndex =
                static_cast<float>(simulation::material::computeGpuMaterialTableIndex(resolvedSolidMaterial));
        }
    });
}

} // namespace derivean::engine::gpu

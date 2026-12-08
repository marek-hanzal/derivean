// One offscreen crosshair fixture covers shoreline thermodynamics, domain seams, cliffs, and the distant horizon (284 lines).
#include "SurfaceProbeSamplingTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

namespace {

using simulation::material::MaterialIdentifier;

struct ProbeSamplingCase {
    const char* name;
    float eastMeters;
    float northMeters;
    std::uint32_t domainIndex;
    float surfaceHeightMeters;
    float depthMeters;
    float bedrockAnomalyMeters;
    float depthRateMetersPerSecond;
    bool oblique;
    MaterialIdentifier expectedMaterial = MaterialIdentifier::Air;
    double expectedTemperatureKelvin = 0.0;
    double expectedTemperatureRateKelvinPerSecond = 0.0;
};

std::vector<engine::gpu::GpuSurfaceCellState> createProbeSamplingFixture() {
    using namespace engine;
    std::vector<gpu::GpuSurfaceCellState> states(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domainIndex = 0; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
        const float halfExtentMeters = static_cast<float>(gpu::computeGpuSurfaceDomainHalfExtentMeters(domainIndex));
        const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        for (std::uint32_t northIndex = 0; northIndex < gpu::gpuSurfaceDomainDimension; ++northIndex) {
            for (std::uint32_t eastIndex = 0; eastIndex < gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                const float eastMeters = (static_cast<float>(eastIndex) + 0.5f) * spacingMeters - halfExtentMeters;
                auto& cell = states[flatSurfaceIndex(domainIndex, eastIndex, northIndex)];
                cell.fluidDepthMeters = 0.25f;
                cell.bedrockElevationMeters = referenceDepthMeters;
                if (domainIndex == 1) {
                    if (eastMeters == 31.5f || eastMeters == 32.5f) {
                        // Smooth grade at the fine domain boundary, with independent variation along both axes.
                        if (eastMeters > 32.0f) {
                            cell.fluidDepthMeters = 0.75f;
                            cell.bedrockElevationMeters += 0.5f;
                            cell.depthRateMetersPerSecond = 4.0f;
                        }
                        if (northIndex >= gpu::gpuSurfaceDomainHalfDimension) {
                            cell.bedrockElevationMeters += 0.25f;
                        }
                    } else {
                        // Flat dry-to-wet shoreline at 40 m, then a cliff at 50 m.
                        const bool isDry = eastMeters < 40.0f;
                        cell.fluidDepthMeters = isDry ? 0.0f : 1.0f;
                        cell.depthRateMetersPerSecond = isDry ? 0.0f : 4.0f;
                        cell.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
                            isDry ? MaterialIdentifier::Basalt : MaterialIdentifier::Water
                        ));
                        cell.temperatureKelvin = isDry ? 1500.0f : 290.0f;
                        cell.temperatureRateKelvinPerSecond = isDry ? -0.5f : 0.125f;
                        cell.solidFraction = isDry ? 1.0f : 0.0f;
                        cell.thermodynamicMaterialIndex = static_cast<float>(
                            simulation::material::computeGpuMaterialTableIndex(
                                isDry ? simulation::material::makeMoltenMaterial(MaterialIdentifier::Basalt)
                                      : MaterialIdentifier::Water
                            )
                        );
                        if (eastMeters == 41.5f) {
                            // This column can supply more depth even on the other side of its owning cell.
                            cell.fluidDepthMeters = 2.0f;
                            cell.temperatureKelvin = 300.0f;
                            cell.temperatureRateKelvinPerSecond = 0.25f;
                        }
                        if (eastMeters >= 50.0f) {
                            cell.fluidDepthMeters = 1.5f;
                            cell.depthRateMetersPerSecond = 8.0f;
                            cell.bedrockElevationMeters += 12.0f;
                        }
                    }
                } else if (domainIndex > 1) {
                    if (eastMeters >= 40.0f * spacingMeters) {
                        cell.fluidDepthMeters = 1.25f;
                        cell.depthRateMetersPerSecond = 4.0f;
                    } else if (domainIndex == 3 && eastMeters < -16256.0f) {
                        cell.fluidDepthMeters = 0.0f;
                    } else if (eastMeters < -40.0f * spacingMeters) {
                        cell.fluidDepthMeters = 0.00025f;
                    }
                }
                cell.momentumEastMetersSquaredPerSecond = 2.0f * cell.fluidDepthMeters;
            }
        }
    }
    return states;
}

bool verifyProbeSamplingCase(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUDevice* gpuDevice,
    const ProbeSamplingCase& samplingCase
) {
    // Oblique rays start one meter west and two meters above the expected hit. At their target
    // distances the spherical drop shifts the intersection by less than the 2 mm spatial tolerance.
    const glm::vec3 originMeters{
        samplingCase.eastMeters - (samplingCase.oblique ? 1.0f : 0.0f),
        samplingCase.surfaceHeightMeters + 2.0f,
        -samplingCase.northMeters
    };
    const glm::vec3 directionUnit = samplingCase.oblique
        ? glm::normalize(glm::vec3{1.0f, -2.0f, 0.0f})
        : glm::vec3{0.0f, -1.0f, 0.0f};
    worldState.cameraState.surfacePositionMeters = originMeters;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#229 acquire probe): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, originMeters, directionUnit, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#229 submit probe): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.trackSubmittedFence(fence, false);
    simulationEngine.pollCompletedReadbacks(worldState, true);

    const auto& probe = worldState.latestSurfaceProbeResult;
    const auto report = engine::world::buildFrameDiagnosticReport(worldState, probe, 16.0f / 10.0f, 0.5f, 0.5f, 60.0);
    const auto& column = report.inspectedVoxelColumn;
    const double bedrockAnomalyMeters =
        column.bedrockElevationMeters - engine::gpu::gpuSurfaceDomainReferenceDepthMeters[samplingCase.domainIndex];
    // The test columns have no imported planetary depth offset. In the dry D3 collar,
    // the planet and local columns have the same physical elevation. The tolerance covers
    // interpolation and subtraction at the fixture's reference depths.
    constexpr double columnToleranceMeters = 0.00005;
    const double heightResidualMeters =
        column.continuousSurfaceHeightMeters - (bedrockAnomalyMeters + column.fluidDepthMeters);
    // Absolute position comparisons also allow for the oblique ray's curvature and root error.
    constexpr double toleranceMeters = 0.002;
    const double expectedEastVelocity = samplingCase.depthMeters > 0.0f ? 2.0 : 0.0;
    const bool checksThermodynamics = samplingCase.expectedMaterial != MaterialIdentifier::Air;
    const bool expectsSolidRock = samplingCase.expectedMaterial == MaterialIdentifier::Basalt;
    const double expectedViscosity = expectsSolidRock ? 1.0e12 :
        simulation::material::computeDynamicViscosityPascalSeconds(
            samplingCase.expectedMaterial, samplingCase.expectedTemperatureKelvin
        );
    const double measuredDepthRateMetersPerSecond =
        column.depthRateMetersPerSecond.value_or(std::numeric_limits<double>::quiet_NaN());
    const double measuredTemperatureRateKelvinPerSecond =
        column.temperatureRateKelvinPerSecond.value_or(std::numeric_limits<double>::quiet_NaN());
    const bool passed = column.hasValidHit && probe.hasRayMetadata &&
        probe.hitDomainIndex == static_cast<float>(samplingCase.domainIndex) &&
        std::abs(column.localEastMeters - samplingCase.eastMeters) < toleranceMeters &&
        std::abs(column.localNorthMeters - samplingCase.northMeters) < toleranceMeters &&
        std::abs(column.continuousSurfaceHeightMeters - samplingCase.surfaceHeightMeters) < toleranceMeters &&
        std::abs(column.fluidDepthMeters - samplingCase.depthMeters) < toleranceMeters &&
        std::abs(bedrockAnomalyMeters - samplingCase.bedrockAnomalyMeters) < toleranceMeters &&
        std::abs(measuredDepthRateMetersPerSecond - samplingCase.depthRateMetersPerSecond) < 0.001 &&
        std::abs(heightResidualMeters) < columnToleranceMeters &&
        std::abs(column.flowEastMetersPerSecond - expectedEastVelocity) < 1.0e-5 &&
        (!checksThermodynamics ||
            (column.materialIdentifier == samplingCase.expectedMaterial &&
             column.temperatureKelvin == samplingCase.expectedTemperatureKelvin &&
             measuredTemperatureRateKelvinPerSecond == samplingCase.expectedTemperatureRateKelvinPerSecond &&
             column.solidFraction == (expectsSolidRock ? 1.0 : 0.0) &&
             std::abs(column.viscosityPascalSeconds / expectedViscosity - 1.0) < 1.0e-4));
    std::printf(
        "[test-gpu] #283 %s: D%.0f E=%.5f N=%.5f height=%.6f depth=%.6f bedrock anomaly=%.6f "
        "flow=%.5f dh/dt=%.5f height residual=%+.7f m "
        "material=%u T=%.2f dT/dt=%.3f solid=%.3f viscosity=%.6g Pa s (%s)\n",
        samplingCase.name, probe.hitDomainIndex, column.localEastMeters, column.localNorthMeters,
        column.continuousSurfaceHeightMeters, column.fluidDepthMeters, bedrockAnomalyMeters,
        column.flowEastMetersPerSecond, measuredDepthRateMetersPerSecond, heightResidualMeters,
        static_cast<unsigned int>(column.materialIdentifier), column.temperatureKelvin, measuredTemperatureRateKelvinPerSecond,
        column.solidFraction, column.viscosityPascalSeconds, passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyDistantProbeViscosity() {
    using namespace simulation::material;
    constexpr double temperatureKelvin = 2250.0;
    constexpr double altitudeMeters = 60000.0; // Beyond the local voxel rendering ceiling.
    const auto primaryMelt = makeMoltenMaterial(MaterialIdentifier::Basalt);
    const auto sampledMelt = makeMoltenMaterial(MaterialIdentifier::Granite);
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.primaryFluidMaterial = primaryMelt;
    world.planetConfiguration.initialMeanTemperatureKelvin = temperatureKelvin;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.currentPlanetState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    auto& materials = world.currentPlanetState.cellMaterialIdentifiers;
    std::fill(materials.begin(), materials.end(), sampledMelt);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.surfacePositionMeters = {0.0f, altitudeMeters, 0.0f};
    world.cameraState.surfacePitchRadians = -1.55f;

    const auto column = engine::world::buildFrameDiagnosticReport(world, {}, 1.0f, 0.5f, 0.5f, 60.0).inspectedVoxelColumn;
    const double expectedViscosity = computeDynamicViscosityPascalSeconds(sampledMelt, temperatureKelvin);
    const double primaryViscosity = computeDynamicViscosityPascalSeconds(primaryMelt, temperatureKelvin);
    const bool passed = column.hasValidHit && column.materialIdentifier == sampledMelt &&
        std::abs(column.temperatureKelvin - temperatureKelvin) < 0.01 && column.solidFraction == 0.0 &&
        std::abs(column.viscosityPascalSeconds / expectedViscosity - 1.0) < 0.001 &&
        std::abs(primaryViscosity / expectedViscosity - 1.0) > 0.1;
    std::printf("[test-gpu] #283 horizon viscosity %.6f Pa s (expected %.6f, primary material %.6f): %s\n",
                column.viscosityPascalSeconds, expectedViscosity, primaryViscosity, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifySurfaceProbeSampling(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = false;
    // The local D3 collar and its live planetary morph target are both flat and dry.
    auto& planet = worldState.initialPlanetState;
    std::ranges::fill(planet.bedrockElevationMeters, worldState.planetConfiguration.referenceFluidDepthMeters);
    std::ranges::fill(planet.fluidDepthMeters, 0.0);
    std::ranges::fill(planet.depthTemperatureProduct, 0.0);
    std::ranges::fill(planet.depthRateMetersPerSecond, 0.0);
    std::ranges::fill(planet.momentumComponentX, 0.0);
    std::ranges::fill(planet.momentumComponentY, 0.0);
    std::ranges::fill(planet.momentumComponentZ, 0.0);
    worldState.currentPlanetState = planet;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.uploadSurfaceStatesBlocking(createProbeSamplingFixture())) {
        return false;
    }

    // The D1 shoreline has wet weights 0.4 and 0.6. At the domain seam, 0.75 of the
    // east-side depth and grade combine with 0.75 of the north-side grade.
    constexpr std::array samplingCases{
        ProbeSamplingCase{"shore dry side vertical", 39.9f, 0.0f, 1, 0.4f, 0.4f, 0.0f, 1.6f, false, MaterialIdentifier::Water, 290.0, 0.125},
        ProbeSamplingCase{"shore wet side vertical", 40.1f, 0.0f, 1, 0.6f, 0.6f, 0.0f, 2.4f, false, MaterialIdentifier::Water, 290.0, 0.125},
        ProbeSamplingCase{"shore dry side oblique", 39.9f, 0.0f, 1, 0.4f, 0.4f, 0.0f, 1.6f, true, MaterialIdentifier::Water, 290.0, 0.125},
        ProbeSamplingCase{"shore wet side oblique", 40.1f, 0.0f, 1, 0.6f, 0.6f, 0.0f, 2.4f, true, MaterialIdentifier::Water, 290.0, 0.125},
        ProbeSamplingCase{"fully dry D1 patch", 39.25f, 0.0f, 1, 0.0f, 0.0f, 0.0f, 0.0f, false, MaterialIdentifier::Basalt, 1500.0, -0.5},
        ProbeSamplingCase{"dry D1 patch edge", 39.5f, 0.0f, 1, 0.0f, 0.0f, 0.0f, 0.0f, false, MaterialIdentifier::Basalt, 1500.0, -0.5},
        ProbeSamplingCase{"D1 submillimeter wet edge", 39.5005f, 0.0f, 1, 0.0005f, 0.0005f, 0.0f, 0.002f, false, MaterialIdentifier::Water, 290.0, 0.125},
        ProbeSamplingCase{"deeper water contributor", 40.85f, 0.0f, 1, 1.35f, 1.35f, 0.0f, 4.0f, false, MaterialIdentifier::Water, 300.0, 0.25},
        ProbeSamplingCase{"fine side of domain seam", 31.75f, 0.25f, 0, 0.25f, 0.25f, 0.0f, 0.0f, false},
        ProbeSamplingCase{"coarse side of domain seam", 32.25f, 0.25f, 1, 1.1875f, 0.625f, 0.5625f, 3.0f, false},
        ProbeSamplingCase{"oblique ray crossing domain seam", 32.25f, 0.25f, 1, 1.1875f, 0.625f, 0.5625f, 3.0f, true},
        ProbeSamplingCase{"lower side of cliff", 49.75f, 0.0f, 1, 1.0f, 1.0f, 0.0f, 4.0f, false},
        ProbeSamplingCase{"upper side of cliff", 50.25f, 0.0f, 1, 13.5f, 1.5f, 12.0f, 8.0f, true},
        ProbeSamplingCase{"D2 smooth column", 322.0f, 0.0f, 2, 1.0f, 1.0f, 0.0f, 3.0f, false},
        ProbeSamplingCase{"D2 quarter-millimeter film", -336.0f, 0.0f, 2, 0.00025f, 0.00025f, 0.0f, 0.0f, false},
        ProbeSamplingCase{"D3 smooth column", 2576.0f, 0.0f, 3, 1.0f, 1.0f, 0.0f, 3.0f, false},
        ProbeSamplingCase{"dry D3 collar at full planetary morph", -16352.0f, 0.0f, 3, 0.0f, 0.0f, 0.0f, 0.0f, false},
    };
    bool passed = true;
    for (const auto& samplingCase : samplingCases) {
        passed = verifyProbeSamplingCase(simulationEngine, worldState, graphicsDevice.deviceHandle(), samplingCase) && passed;
    }
    return verifyDistantProbeViscosity() && passed;
}

} // namespace derivean::application::test

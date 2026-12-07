#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cstring>

namespace derivean::application::test {
namespace {

namespace planetary = simulation::planet;
namespace material = simulation::material;
namespace gpuSimulation = render::simulation;
constexpr auto water = material::MaterialIdentifier::Water;

class LandingResources {
public:
    LandingResources() = default;
    LandingResources(const LandingResources&) = delete;
    LandingResources& operator=(const LandingResources&) = delete;
    ~LandingResources() {
        gpuSimulation::discardPendingAsyncSurfaceCacheCapture(resources, persistence);
        gpuSimulation::releaseGpuSimulationResources(resources);
    }

    gpuSimulation::GpuSimulationResources resources{};
    gpuSimulation::SurfaceRegionPersistenceState persistence{};
};

struct FilmFixture {
    const char* name;
    double depthMeters;
    double expectedThermalDepthMeters;
    double expectedTemperatureKelvin;
    bool hasDryCorner;
};

bool verifyFilmLanding(const render::device::GraphicsDevice& graphicsDevice, const FilmFixture& fixture) {
    using namespace engine;
    constexpr double liquidTemperatureKelvin = 290.0;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = water;
    configuration.initialMeanTemperatureKelvin = liquidTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    worldState.isSimulationPaused = true;
    auto& initialState = worldState.initialPlanetState;
    initialState = planetary::initializePlanetState(worldState.planetGrid, configuration);

    const auto setColumn = [&initialState](std::uint32_t cellIndex, double depthMeters, double temperatureKelvin) {
        initialState.fluidDepthMeters[cellIndex] = depthMeters;
        initialState.temperatureKelvin[cellIndex] = temperatureKelvin;
        initialState.depthTemperatureProduct[cellIndex] = depthMeters *
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, water);
    };
    for (std::uint32_t cellIndex = 0; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        setColumn(cellIndex, fixture.depthMeters, liquidTemperatureKelvin);
    }

    // The target triangle's normalized vertex sum gives equal spherical barycentric weights at its center.
    const auto landingHint = simulation::sphere::computeDirectionFromGeographicDegrees(14.0, -21.3);
    const auto landingTriangle = simulation::sphere::locateDelaunayBarycentric(worldState.planetGrid, landingHint);
    const auto& corners = landingTriangle.vertexCellIndices;
    const auto& directions = worldState.planetGrid.cellDirections;
    const auto landingDirection = simulation::math::normalizeVector(simulation::math::addVectors(
        simulation::math::addVectors(directions[corners[0]], directions[corners[1]]), directions[corners[2]]
    ));
    if (fixture.hasDryCorner) {
        setColumn(corners[0], 0.0, liquidTemperatureKelvin);
        setColumn(corners[2], 0.0004, 310.0);
    }
    worldState.currentPlanetState = initialState;

    LandingResources landing;
    auto& resources = landing.resources;
    auto& persistence = landing.persistence;
    if (!gpuSimulation::initializeGpuSimulationResources(graphicsDevice, worldState, resources) ||
        !gpuSimulation::syncCurrentPlanetStateBlocking(resources, worldState)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): committed planet setup\n", fixture.name);
        return false;
    }

    for (const auto corner : corners) {
        const auto& committed = worldState.currentPlanetState;
        if (std::abs(committed.fluidDepthMeters[corner] - initialState.fluidDepthMeters[corner]) > 1.0e-10 ||
            std::abs(committed.temperatureKelvin[corner] - initialState.temperatureKelvin[corner]) > 0.001) {
            std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): unexpected committed source column\n", fixture.name);
            return false;
        }
    }

    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    gpuSimulation::resetSurfaceRegionPersistence(persistence, worldState, true, &resources);
    world::landAtPlanetDirection(worldState, landingDirection);
    gpuSimulation::preparePendingSurfaceTransition(resources, persistence, worldState);
    const auto& history = persistence.activeRegionHistory;
    std::vector<gpu::GpuSurfaceCellState> surfaceStates;
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels || worldState.completedSimulationSteps != 0U ||
        !history.hasCreationSpatialPatch ||
        simulation::math::computeDotProduct(history.creationAnchor.anchorDirection, landingDirection) < 1.0 - 1.0e-12 ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceStates)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): fresh landing did not commit\n", fixture.name);
        return false;
    }
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    const auto sampleIndex = flatSurfaceIndex(0, centerIndex, centerIndex);
    const auto freshSample = surfaceStates[sampleIndex];
    const auto& footProbe = worldState.latestSurfaceProbeResult;
    const double expectedFootHeightMeters =
        freshSample.bedrockElevationMeters + fixture.expectedThermalDepthMeters - configuration.referenceFluidDepthMeters +
        freshSample.fluidDepthMeters - gpu::gpuSurfaceDomainReferenceDepthMeters[0];
    const double footHeightErrorMeters = std::abs(footProbe.footCenterSurfaceHeightMeters - expectedFootHeightMeters);
    const bool footHeightMatches = footProbe.patchValidFlag > 0.5f && footHeightErrorMeters < 0.003;

    // Rebuild the same initializer input using only the captured vertices, as Path B replay does.
    const auto replayPatch = gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
        worldState.planetGrid, configuration, history.creationPrimaryMaterial, history.creationAnchor,
        history.creationPlanetSnapshotEpoch, persistence.recordedPlanetCellSnapshots
    );
    if (!replayPatch.hasSpatialSamples || !gpuSimulation::initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources, configuration, history.creationAnchorSpecificEnthalpyEquivalentKelvin,
            history.creationPrimaryMaterial, history.creationAnchor, history.creationElapsedTimeSeconds,
            history.creationThermalColumnDepthMeters, &replayPatch, history.creationInteriorColumn, true
        ) || !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceStates)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): recorded-vertex reconstruction\n", fixture.name);
        return false;
    }
    const bool replayMatches = std::memcmp(&freshSample, &surfaceStates[sampleIndex], sizeof(freshSample)) == 0;

    // The local radiative step uses a numerical divisor floor without changing the reconstructed planetary depth.
    SDL_GPUCommandBuffer* thermalCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (thermalCommandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): acquire thermal command\n", fixture.name);
        return false;
    }
    const auto executedThermalPasses = gpuSimulation::dispatchSurfaceRadiativeCoolingPassWithClock(
        thermalCommandBuffer, resources, worldState, worldState.surfaceAnchor,
        world::readWorldSimulationClock(worldState), world::kCanonicalMicroStepSeconds
    );
    if (executedThermalPasses == 0U) {
        SDL_CancelGPUCommandBuffer(thermalCommandBuffer);
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): thermal dispatch\n", fixture.name);
        return false;
    }
    if (!SDL_SubmitGPUCommandBuffer(thermalCommandBuffer) ||
        !gpuSimulation::downloadActiveSurfaceStates(resources, surfaceStates)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#234 %s): thermal submission or readback\n", fixture.name);
        return false;
    }
    const auto& heatedSample = surfaceStates[sampleIndex];
    const bool retainedThermalDepth = heatedSample.thermalColumnDepthMeters == freshSample.thermalColumnDepthMeters;

    const bool wet = fixture.expectedThermalDepthMeters > 0.0;
    const double depthToleranceMeters = 1.0e-8;
    const double thermalDepthErrorMeters = std::abs(freshSample.thermalColumnDepthMeters - fixture.expectedThermalDepthMeters);
    const double specificEnthalpy = freshSample.fluidDepthMeters > 0.0f
        ? (static_cast<double>(freshSample.depthTemperatureProduct) + freshSample.depthTemperatureProductLow) /
            freshSample.fluidDepthMeters
        : 0.0;
    const bool wetStateMatches = std::abs(freshSample.temperatureKelvin - fixture.expectedTemperatureKelvin) < 0.002 &&
        freshSample.fluidDepthMeters > 0.0f &&
        freshSample.solidFraction == 0.0f &&
        freshSample.gpuMaterialIndex == static_cast<float>(material::computeGpuMaterialTableIndex(water)) &&
        std::abs(specificEnthalpy -
            material::computeSpecificEnthalpyEquivalentKelvin(fixture.expectedTemperatureKelvin, water)) < 0.002;
    const bool passed = footHeightMatches && replayMatches && retainedThermalDepth && (wet
        ? (thermalDepthErrorMeters < depthToleranceMeters && wetStateMatches)
        : (freshSample.thermalColumnDepthMeters == 0.0f && std::isfinite(freshSample.temperatureKelvin)));
    std::printf(
        "[test-gpu] #234 %s %s: thermal depth=%.9g m temperature=%.5f K solid=%.4f enthalpy=%.6f K "
        "foot error=%.6f m replay=%s depth after heat=%.9g m\n",
        fixture.name, passed ? "PASS" : "FAIL", freshSample.thermalColumnDepthMeters, freshSample.temperatureKelvin,
        freshSample.solidFraction, specificEnthalpy, footHeightErrorMeters, replayMatches ? "identical" : "different",
        heatedSample.thermalColumnDepthMeters
    );
    return passed;
}

} // namespace

bool verifyLandingThinFilm(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::array fixtures{
        FilmFixture{"0.1 mm film", 0.0001, 0.0001, 290.0, false},
        FilmFixture{"1 mm control", 0.001, 0.001, 290.0, false},
        // The wet corners have a 1:4 depth ratio, giving (290 + 4 * 310) / 5 = 306 K.
        FilmFixture{"mixed dry and wet corners", 0.0001, 0.0005 / 3.0, 306.0, true},
        FilmFixture{"dry source", 0.0, 0.0, 0.0, false},
    };
    bool passed = true;
    for (const auto& fixture : fixtures) {
        passed = verifyFilmLanding(graphicsDevice, fixture) && passed;
    }
    return passed;
}

} // namespace derivean::application::test

// One landing fixture checks reconstructed depth, replay and thermal evolution on the production GPU (346 lines).
#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <span>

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

bool verifyFilmThermalStep(
    LandingResources& landing,
    engine::world::SimulationWorldState& worldState,
    const FilmFixture& fixture,
    std::uint32_t planetCellIndex,
    std::span<const engine::gpu::GpuSurfaceCellState> surfaceBefore,
    std::vector<engine::gpu::GpuSurfaceCellState>& surfaceAfter
) {
    using namespace engine;
    using derivean::simulation::pipeline::SimulationPassIdentifier;
    using derivean::simulation::pipeline::simulationPassIdentifierBit;
    auto& resources = landing.resources;
    const auto hostColumn = gpuSimulation::sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    const bool comparePlanet = !fixture.hasDryCorner;
    const bool wetColumn = fixture.expectedThermalDepthMeters > 0.0;
    // At 290 K the 30 s loss crosses the freezing plateau for a 0.1 mm film.
    const double intervalSeconds = comparePlanet ? 30.0 : world::kCanonicalMicroStepSeconds;
    auto* commands = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commands == nullptr) {
        return false;
    }
    if (!gpuSimulation::beginFrameSubmission(commands, resources, landing.persistence, worldState)) {
        SDL_CancelGPUCommandBuffer(commands);
        gpuSimulation::trackSubmittedFence(resources, landing.persistence, nullptr, false, &worldState);
        return false;
    }
    const auto initialClock = world::readWorldSimulationClock(worldState);
    if (comparePlanet) {
        gpuSimulation::dispatchPlanetRadiativeCoolingPass(commands, resources, worldState, initialClock, intervalSeconds);
    }
    const auto executedPasses = gpuSimulation::dispatchSurfaceRadiativeCoolingPassWithClock(
        commands, resources, worldState, worldState.surfaceAnchor, initialClock, intervalSeconds
    );
    constexpr std::uint64_t requiredPasses =
        simulationPassIdentifierBit(SimulationPassIdentifier::SurfaceRadiativeCooling) |
        simulationPassIdentifierBit(SimulationPassIdentifier::SurfaceAnchorInteriorStep);
    if ((executedPasses & requiredPasses) != requiredPasses) {
        SDL_CancelGPUCommandBuffer(commands);
        gpuSimulation::trackSubmittedFence(resources, landing.persistence, nullptr, false, &worldState);
        std::fprintf(stderr, "[test-gpu] FAILED (#317 %s): required thermal passes not dispatched\n", fixture.name);
        return false;
    }
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    gpuSimulation::trackSubmittedFence(resources, landing.persistence, fence, false, &worldState);
    std::array<gpuSimulation::SurfaceDomainLedgerEntry, gpu::gpuSurfaceDomainCount> boundaryLedger{};
    gpuSimulation::SurfaceAnchorInteriorColumn evolvedInterior{};
    if (fence == nullptr ||
        !gpuSimulation::downloadActiveSurfaceAndLedger(resources, surfaceAfter, boundaryLedger, evolvedInterior) ||
        (comparePlanet && !gpuSimulation::syncCurrentPlanetStateBlocking(resources, worldState))) {
        return false;
    }

    constexpr double depthToleranceMeters = 1.0e-9;
    constexpr double temperatureToleranceKelvin = 0.002;
    constexpr double solidFractionTolerance = 0.0001;
    constexpr double columnEnthalpyTolerance = 1.0e-7;
    const auto& planet = worldState.currentPlanetState;
    const double planetaryTemperatureKelvin = planet.temperatureKelvin[planetCellIndex];
    const double planetarySolidFraction = planet.solidFraction[planetCellIndex];
    const double planetaryColumnEnthalpy = planet.depthTemperatureProduct[planetCellIndex];
    const double interiorColumnEnthalpy =
        static_cast<double>(evolvedInterior.depthEnthalpyHigh) + evolvedInterior.depthEnthalpyLow;
    const double expectedHostEnthalpy = fixture.expectedThermalDepthMeters *
        material::computeSpecificEnthalpyEquivalentKelvin(fixture.expectedTemperatureKelvin, water);
    const double hostColumnEnthalpy = static_cast<double>(hostColumn.depthEnthalpyHigh) + hostColumn.depthEnthalpyLow;
    const bool correctHost = std::abs(hostColumn.thermalColumnDepthMeters - fixture.expectedThermalDepthMeters) <=
            depthToleranceMeters &&
        std::abs(hostColumnEnthalpy - expectedHostEnthalpy) <= columnEnthalpyTolerance;
    const bool correctInterior = std::abs(evolvedInterior.thermalColumnDepthMeters - fixture.expectedThermalDepthMeters) <=
            depthToleranceMeters &&
        (!comparePlanet || std::abs(interiorColumnEnthalpy - planetaryColumnEnthalpy) <= columnEnthalpyTolerance);

    bool allDomainsMatch = true;
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        const auto index = flatSurfaceIndex(domain, centerIndex, centerIndex);
        const auto& before = surfaceBefore[domain];
        const auto& after = surfaceAfter[index];
        const bool sameDepth = after.thermalColumnDepthMeters == before.thermalColumnDepthMeters &&
            after.fluidDepthMeters == before.fluidDepthMeters;
        const bool wetPhaseMatches = std::abs(after.temperatureKelvin - planetaryTemperatureKelvin) <=
                temperatureToleranceKelvin &&
            std::abs(after.solidFraction - planetarySolidFraction) <= solidFractionTolerance;
        const bool dryColumnUnchanged =
            after.temperatureKelvin == before.temperatureKelvin &&
            after.solidFraction == before.solidFraction &&
            after.temperatureRateKelvinPerSecond == 0.0f &&
            after.depthTemperatureProduct == before.depthTemperatureProduct &&
            after.depthTemperatureProductLow == before.depthTemperatureProductLow &&
            after.cumulativeRadiatedDepthTemperature == before.cumulativeRadiatedDepthTemperature &&
            after.cumulativeRadiatedDepthTemperatureLow == before.cumulativeRadiatedDepthTemperatureLow;
        bool wetEnergyMatches = false;
        if (comparePlanet && wetColumn && after.fluidDepthMeters > 0.0f) {
            // Local storage uses hydrodynamic depth. Scale back to the measured thermal column for the budget.
            const double physicalDepthRatio = static_cast<double>(after.thermalColumnDepthMeters) / after.fluidDepthMeters;
            const double surfaceColumnEnthalpy = physicalDepthRatio *
                (static_cast<double>(after.depthTemperatureProduct) + after.depthTemperatureProductLow);
            const double surfaceRadiation = physicalDepthRatio * (
                (static_cast<double>(after.cumulativeRadiatedDepthTemperature) + after.cumulativeRadiatedDepthTemperatureLow) -
                (static_cast<double>(before.cumulativeRadiatedDepthTemperature) + before.cumulativeRadiatedDepthTemperatureLow)
            );
            wetEnergyMatches = std::abs(surfaceColumnEnthalpy - planetaryColumnEnthalpy) <= columnEnthalpyTolerance &&
                std::abs(surfaceRadiation - planet.cumulativeRadiatedDepthTemperature[planetCellIndex]) <= columnEnthalpyTolerance;
        }
        allDomainsMatch &= sameDepth && (!comparePlanet ||
            (wetColumn ? wetPhaseMatches && wetEnergyMatches : dryColumnUnchanged));

    }

    const auto& sample = surfaceAfter[flatSurfaceIndex(0U, centerIndex, centerIndex)];
    const bool crossesFreezingPlateau = fixture.depthMeters != 0.0001 || (planetarySolidFraction > 0.0 && planetarySolidFraction < 1.0);
    const bool passed = correctHost && correctInterior && allDomainsMatch && (!comparePlanet || crossesFreezingPlateau);
    std::printf(
        "[test-gpu] #317 %s: host depth=%.9g m interior depth=%.9g m H=%.9g K*m, "
        "planet H=%.9g K*m T=%.5f K solid=%.6f, surface T=%.5f K solid=%.6f (%s)\n",
        fixture.name, hostColumn.thermalColumnDepthMeters, evolvedInterior.thermalColumnDepthMeters,
        interiorColumnEnthalpy, planetaryColumnEnthalpy, planetaryTemperatureKelvin, planetarySolidFraction,
        sample.temperatureKelvin, sample.solidFraction, passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyFilmLanding(const render::device::GraphicsDevice& graphicsDevice, const FilmFixture& fixture) {
    using namespace engine;
    constexpr double liquidTemperatureKelvin = 290.0;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = water;
    configuration.initialMeanTemperatureKelvin = liquidTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    // Keep the interior pass active, but isolate longwave cooling in the comparison.
    auto& interior = configuration.interiorConfiguration;
    interior.enableInteriorGeothermalHeat = true;
    interior.enableMantleConvectionAndPlumes = false;
    interior.enableCrustalGrowth = false;
    interior.enableDifferentiationAndIsostasy = false;
    interior.enableRadiogenicDecay = false;
    interior.crustThermalConductivityWattsPerMeterKelvin = 0.0;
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
        worldState.planetGrid, configuration, history.creationAnchor,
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

    std::array<gpu::GpuSurfaceCellState, gpu::gpuSurfaceDomainCount> surfaceBefore{};
    for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        surfaceBefore[domain] = surfaceStates[flatSurfaceIndex(domain, centerIndex, centerIndex)];
    }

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
    const bool passed = footHeightMatches && replayMatches && (wet
        ? (thermalDepthErrorMeters < depthToleranceMeters && wetStateMatches)
        : (freshSample.thermalColumnDepthMeters == 0.0f && std::isfinite(freshSample.temperatureKelvin)));
    std::printf(
        "[test-gpu] #234 %s %s: thermal depth=%.9g m temperature=%.5f K solid=%.4f enthalpy=%.6f K "
        "foot error=%.6f m replay=%s\n",
        fixture.name, passed ? "PASS" : "FAIL", freshSample.thermalColumnDepthMeters, freshSample.temperatureKelvin,
        freshSample.solidFraction, specificEnthalpy, footHeightErrorMeters, replayMatches ? "identical" : "different"
    );
    const bool thermalStepPassed = verifyFilmThermalStep(landing, worldState, fixture, corners[0], surfaceBefore, surfaceStates);
    return passed && thermalStepPassed;
}

} // namespace

bool verifyLandingThinFilm(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::array fixtures{
        FilmFixture{"0.1 mm film", 0.0001, 0.0001, 290.0, false},
        FilmFixture{"0.5 µm film", 0.0000005, 0.0000005, 290.0, false},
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

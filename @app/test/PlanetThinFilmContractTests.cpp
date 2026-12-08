// Cohesive #170 GPU contract for planetary film conservation, radiation and wet/dry transport (281 lines).
#include "PlanetThinFilmContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::application::test {
namespace {

namespace material = derivean::simulation::material;
using engine::gpu::GpuPlanetCellState;
constexpr float waterTemperatureKelvin = 290.0f;
constexpr float thinFilmDepthMeters = 0.0004f;
constexpr double liveStepSeconds = 1.0 / 60.0;

double readColumnEnthalpy(const GpuPlanetCellState& cell) {
    return static_cast<double>(cell.depthTemperatureProduct) + cell.depthTemperatureProductLow;
}

engine::world::SimulationWorldState makeThinFilmWorld(double gravityMetersPerSecondSquared) {
    auto world = engine::world::createInitialSimulationWorld(170ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = waterTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.astronomyConfiguration.enableCoriolisForce = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    world.initialPlanetState = derivean::simulation::planet::initializePlanetState(world.planetGrid, configuration);
    return world;
}

void seedThinFilmCell(derivean::simulation::planet::PlanetState& state, std::size_t cell, float depthMeters) {
    const double specificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, material::MaterialIdentifier::Water
    );
    state.fluidDepthMeters[cell] = depthMeters;
    state.depthTemperatureProduct[cell] = static_cast<double>(depthMeters) * specificEnthalpy;
    state.temperatureKelvin[cell] = waterTemperatureKelvin;
    state.solidFraction[cell] = depthMeters > 0.0f ? 0.0 : 1.0;
    state.cellMaterialIdentifiers[cell] = depthMeters > 0.0f
        ? material::MaterialIdentifier::Water
        : material::MaterialIdentifier::Bedrock;
}

bool verifyStationaryThinFilmAndDryColumn(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = makeThinFilmWorld(0.0);
    constexpr std::array depthsMeters{thinFilmDepthMeters, 0.0f, 0.002f};
    const auto water = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double volumetricHeatCapacity = water.referenceDensityKilogramsPerCubicMeter *
        water.specificHeatCapacityJoulesPerKilogramKelvin;
    double initialVolumeCubicMeters = 0.0;
    for (std::size_t cell = 0; cell < world.planetGrid.totalCellCount; ++cell) {
        const float depthMeters = depthsMeters[cell % depthsMeters.size()];
        seedThinFilmCell(world.initialPlanetState, cell, depthMeters);
        initialVolumeCubicMeters += depthMeters * world.planetGrid.cellAreasSquareMeters[cell];
    }
    world.initialPlanetState.initialTotalFluidMassKilograms = initialVolumeCubicMeters *
        water.referenceDensityKilogramsPerCubicMeter;
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine engine;
    std::vector<GpuPlanetCellState> before;
    std::vector<GpuPlanetCellState> after;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantle;
    if (!engine.initialize(graphicsDevice, world) ||
        !engine.downloadActivePlanetAndMantleStates(before, mantle)) {
        return false;
    }

    auto* liveCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (liveCommandBuffer == nullptr) {
        return false;
    }
    const double consumedStep = engine::world::consumeFrameSimulationDeltaSeconds(world, liveStepSeconds);
    engine.dispatchFrameSimulation(
        liveCommandBuffer, world, consumedStep, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
    );
    auto* liveFence = SDL_SubmitGPUCommandBufferAndAcquireFence(liveCommandBuffer);
    engine.trackSubmittedFence(liveFence, false, &world);
    if (liveFence == nullptr || !engine.downloadActivePlanetAndMantleStates(after, mantle) ||
        !engine.syncCurrentPlanetStateBlocking(world) || after.size() != before.size()) {
        return false;
    }

    bool livePassed = std::abs(world.latestPlanetDiagnostics.relativeMassDrift) < 2.0e-12 &&
        world.latestPlanetDiagnostics.minimumDepthMeters == 0.0;
    for (std::size_t cell = 0; cell < before.size(); ++cell) {
        livePassed = livePassed && after[cell].fluidDepthMeters == depthsMeters[cell % depthsMeters.size()] &&
            readColumnEnthalpy(after[cell]) == readColumnEnthalpy(before[cell]) &&
            std::abs(after[cell].temperatureKelvin - before[cell].temperatureKelvin) < 0.0001f &&
            after[cell].outgoingLongwaveFluxWattsPerSquareMeter == 0.0f &&
            after[cell].solidFraction == before[cell].solidFraction &&
            after[cell].gpuMaterialIndex == before[cell].gpuMaterialIndex;
    }
    std::printf(
        "[test-gpu] #170 stationary live: film depth=%.6f mm T=%.6f K solid=%.3f H=%.9g K*m, "
        "dry depth=%.6f mm, mass drift=%+.6g (%s)\n",
        after[0].fluidDepthMeters * 1000.0, after[0].temperatureKelvin, after[0].solidFraction,
        readColumnEnthalpy(after[0]), after[1].fluidDepthMeters * 1000.0,
        world.latestPlanetDiagnostics.relativeMassDrift, livePassed ? "PASS" : "FAIL"
    );

    world.planetConfiguration.enableRadiativeCoolingToSpace = true;
    auto* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (jumpCommandBuffer == nullptr) {
        return false;
    }
    engine.dispatchRadiativeTimeJump(jumpCommandBuffer, world, liveStepSeconds);
    auto* jumpFence = SDL_SubmitGPUCommandBufferAndAcquireFence(jumpCommandBuffer);
    engine.trackSubmittedFence(jumpFence, false, &world);
    if (jumpFence == nullptr || !engine.downloadActivePlanetAndMantleStates(after, mantle) || after.size() != before.size()) {
        return false;
    }

    // One tick cools the film by less than 0.004 K. The initial Stefan-Boltzmann flux bounds the
    // energy change to within 0.01%; 1% also allows GPU arithmetic error in the production approximation.
    const double initialFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
        water.thermalEmissivity, waterTemperatureKelvin, world.planetConfiguration.spaceBackgroundTemperatureKelvin
    );
    const double expectedRadiated = initialFlux * liveStepSeconds / volumetricHeatCapacity;
    bool jumpPassed = true;
    for (std::size_t cell = 0; cell < before.size(); ++cell) {
        const bool hasWater = before[cell].fluidDepthMeters > 0.0f;
        const double enthalpyLoss = readColumnEnthalpy(before[cell]) - readColumnEnthalpy(after[cell]);
        const double accumulatedRadiation = static_cast<double>(after[cell].cumulativeRadiatedDepthTemperature) +
            after[cell].cumulativeRadiatedDepthTemperatureLow;
        const bool energyMatches = hasWater
            ? std::abs(enthalpyLoss - expectedRadiated) < expectedRadiated * 0.01 &&
                std::abs(enthalpyLoss - accumulatedRadiation) < expectedRadiated * 0.01
            : enthalpyLoss == 0.0 && accumulatedRadiation == 0.0 && after[cell].outgoingLongwaveFluxWattsPerSquareMeter == 0.0f;
        jumpPassed = jumpPassed && energyMatches &&
            after[cell].fluidDepthMeters == before[cell].fluidDepthMeters &&
            after[cell].gpuMaterialIndex == before[cell].gpuMaterialIndex &&
            after[cell].solidFraction == before[cell].solidFraction &&
            std::abs(after[cell].temperatureKelvin - waterTemperatureKelvin) < (hasWater ? 0.005f : 0.001f);
    }
    std::printf(
        "[test-gpu] #170 thermal jump: thin film T=%.6f K radiated=%.9g / %.9g K*m, "
        "dry T=%.6f K H=%.9g K*m (%s)\n",
        after[0].temperatureKelvin, static_cast<double>(after[0].cumulativeRadiatedDepthTemperature) +
            after[0].cumulativeRadiatedDepthTemperatureLow,
        expectedRadiated, after[1].temperatureKelvin, readColumnEnthalpy(after[1]), jumpPassed ? "PASS" : "FAIL"
    );
    return livePassed && jumpPassed;
}

bool verifyThinFilmDrainsIntoDryNeighbors(
    const render::device::GraphicsDevice& graphicsDevice, float donorDepthMeters
) {
    constexpr double gravity = 9.80665;
    constexpr std::size_t donor = 0U;
    auto world = makeThinFilmWorld(gravity);
    auto& grid = world.planetGrid;
    auto& initial = world.initialPlanetState;
    for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
        seedThinFilmCell(initial, cell, cell == donor ? donorDepthMeters : 0.0f);
        initial.bedrockElevationMeters[cell] = 4096.0;
    }
    world.currentPlanetState = initial;
    std::vector<bool> expectedWetCells(grid.totalCellCount, false);
    double outwardEdgeLengthMeters = 0.0;
    for (std::size_t incidentEdge = 0; incidentEdge < grid.cellPolygonVertexCounts[donor]; ++incidentEdge) {
        const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[donor][incidentEdge]];
        const auto neighbor = edge.firstCellIndex == donor ? edge.secondCellIndex : edge.firstCellIndex;
        expectedWetCells[neighbor] = true;
        outwardEdgeLengthMeters += edge.edgeLengthMeters;
    }
    const double donorAreaSquareMeters = grid.cellAreasSquareMeters[donor];
    // All neighbors are dry and initially at rest. The Rusanov outflow per face is L h sqrt(g h) / 2.
    // The small upward interval guard absorbs FP32 geometry/step rounding at exact depletion.
    constexpr double floatRoundingGuard = 16.0 * std::numeric_limits<float>::epsilon();
    const double drainSeconds = (1.0 + floatRoundingGuard) * 2.0 * donorAreaSquareMeters /
        (outwardEdgeLengthMeters * std::sqrt(gravity * donorDepthMeters));

    render::simulation::GpuSimulationResources resources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, world, resources)) {
        return false;
    }
    std::vector<GpuPlanetCellState> cells(grid.totalCellCount);
    const bool downloaded = [&] {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        // Dispatch only the planetary pass. The controlled SCVT interval is much longer than a local surface tick.
        render::simulation::dispatchPlanetContinuumStep(commandBuffer, resources, world, 0.0, drainSeconds);
        if (!SDL_SubmitGPUCommandBuffer(commandBuffer) || !SDL_WaitForGPUIdle(graphicsDevice.deviceHandle())) {
            return false;
        }
        return render::simulation::downloadBufferBlocking(
            graphicsDevice.deviceHandle(),
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetDownloadBuffer,
            cells.data(),
            static_cast<std::uint32_t>(cells.size() * sizeof(GpuPlanetCellState))
        );
    }();
    render::simulation::releaseGpuSimulationResources(resources);
    if (!downloaded) {
        return false;
    }

    std::size_t wetNeighbors = 0;
    bool wetExtentAndPhaseMatch = true;
    const auto waterMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)
    );
    double volumeAfter = 0.0;
    double enthalpyAfter = 0.0;
    for (std::size_t cell = 0; cell < cells.size(); ++cell) {
        const bool hasFluidColumn = cells[cell].fluidDepthMeters > 0.0f;
        wetExtentAndPhaseMatch = wetExtentAndPhaseMatch && hasFluidColumn == expectedWetCells[cell];
        if (cell != donor && hasFluidColumn) {
            ++wetNeighbors;
            wetExtentAndPhaseMatch = wetExtentAndPhaseMatch && cells[cell].solidFraction == 0.0f &&
                cells[cell].gpuMaterialIndex == waterMaterialIndex &&
                std::abs(cells[cell].temperatureKelvin - waterTemperatureKelvin) < 0.001f;
        }
        volumeAfter += cells[cell].fluidDepthMeters * grid.cellAreasSquareMeters[cell];
        enthalpyAfter += readColumnEnthalpy(cells[cell]) * grid.cellAreasSquareMeters[cell];
    }
    const double volumeBefore = donorDepthMeters * donorAreaSquareMeters;
    const double enthalpyBefore = initial.depthTemperatureProduct[donor] * donorAreaSquareMeters;
    const double relativeVolumeChange = volumeAfter / volumeBefore - 1.0;
    const double relativeEnthalpyChange = enthalpyAfter / enthalpyBefore - 1.0;
    constexpr double transferTolerance = 4.0e-6;
    const auto bedrockMaterialIndex = static_cast<float>(
        material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Bedrock)
    );
    const bool passed = cells[donor].fluidDepthMeters == 0.0f && readColumnEnthalpy(cells[donor]) == 0.0 &&
        cells[donor].solidFraction == 1.0f && cells[donor].gpuMaterialIndex == bedrockMaterialIndex &&
        cells[donor].momentumComponentX == 0.0f && cells[donor].momentumComponentY == 0.0f &&
        cells[donor].momentumComponentZ == 0.0f &&
        wetExtentAndPhaseMatch &&
        std::abs(relativeVolumeChange) < transferTolerance && std::abs(relativeEnthalpyChange) < transferTolerance;
    std::printf(
        "[test-gpu] #170 drain %.3f mm: donor depth=%.6f mm H=%.9g K*m, wet neighbors=%zu, "
        "volume drift=%+.6g, enthalpy drift=%+.6g (%s)\n",
        donorDepthMeters * 1000.0, cells[donor].fluidDepthMeters * 1000.0, readColumnEnthalpy(cells[donor]), wetNeighbors,
        relativeVolumeChange, relativeEnthalpyChange, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifyPlanetThinFilmDepth(const render::device::GraphicsDevice& graphicsDevice) {
    const bool stationaryPassed = verifyStationaryThinFilmAndDryColumn(graphicsDevice);
    // On a 4096 m datum an absolute-elevation sum can round these films up or to zero.
    const bool drainPassed = verifyThinFilmDrainsIntoDryNeighbors(graphicsDevice, thinFilmDepthMeters);
    const bool smallerDrainPassed = verifyThinFilmDrainsIntoDryNeighbors(graphicsDevice, 0.0001f);
    return stationaryPassed && drainPassed && smallerDrainPassed;
}

} // namespace derivean::application::test

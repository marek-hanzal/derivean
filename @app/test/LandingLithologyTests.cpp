// Cohesive GPU fixture for landed, replayed, and nearby-shifted lithology at the same planetary boundary (281 lines).
#include "LandingLithologyTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <span>
#include <vector>

namespace derivean::application::test {

namespace {

namespace math = simulation::math;
using simulation::material::MaterialIdentifier;

constexpr double fixtureTemperatureKelvin = 700.0;
// The temperature is reconstructed from planetary and local FP32 column states.
constexpr double temperatureToleranceKelvin = 0.02;

bool landAt(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    const math::Vector3Double& direction,
    bool expectNearbyShift = false
) {
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(worldState, direction);
    if (worldState.pendingSurfaceTransition.isNearbyFootprintShift != expectNearbyShift) {
        std::fprintf(stderr, "[test-gpu] #235 landing fixture selected the wrong transition path\n");
        return false;
    }
    simulationEngine.preparePendingSurfaceTransition(worldState);
    const bool committed = worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels &&
        !simulationEngine.isSurfaceTransitionInProgress() &&
        math::computeDotProduct(worldState.surfaceAnchor.anchorDirection, direction) > 1.0 - 1.0e-10 &&
        worldState.completedSimulationSteps == 0U;
    if (!committed) {
        std::fprintf(stderr, "[test-gpu] #235 paused landing did not commit\n");
    }
    return committed;
}

bool checkLandingMaterial(
    const engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuSurfaceCellState> surfaceStates,
    MaterialIdentifier expectedMaterial
) {
    const auto horizonSample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const auto expectedSlot = simulation::material::computeGpuMaterialTableIndex(expectedMaterial);
    const auto horizonSlot = simulation::material::computeGpuMaterialTableIndex(horizonSample.materialIdentifier);
    bool matches = horizonSample.materialIdentifier == expectedMaterial && horizonSample.solidFraction == 1.0 &&
        std::abs(horizonSample.temperatureKelvin - fixtureTemperatureKelvin) < temperatureToleranceKelvin;
    constexpr auto centerCell = engine::gpu::gpuSurfaceDomainDimension / 2U;
    for (std::uint32_t domain = 0U; domain < engine::gpu::gpuSurfaceDomainCount; ++domain) {
        const auto& cell = surfaceStates[flatSurfaceIndex(domain, centerCell, centerCell)];
        const bool domainMatches = cell.gpuMaterialIndex == static_cast<float>(expectedSlot) &&
            cell.solidFraction == 1.0f &&
            std::abs(cell.temperatureKelvin - fixtureTemperatureKelvin) < temperatureToleranceKelvin;
        std::fprintf(
            domainMatches ? stdout : stderr,
            "[test-gpu] #235 %s side D%u: horizon slot=%u landed slot=%.0f temperature=%.3f K solid=%.3f (%s)\n",
            expectedMaterial == MaterialIdentifier::Granite ? "Granite" : "Basalt",
            domain, static_cast<unsigned>(horizonSlot), cell.gpuMaterialIndex, cell.temperatureKelvin,
            cell.solidFraction, domainMatches ? "PASS" : "FAIL"
        );
        matches = matches && domainMatches;
    }
    return matches;
}


bool verifyNearbyBoundary(
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    const math::Vector3Double& boundaryDirection,
    const math::Vector3Double& graniteVertexDirection,
    bool dryParent
) {
    constexpr std::uint32_t childDomain = 0U;
    constexpr double spacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[childDomain];
    // A 100.25 m shift exposes all D0 cells while keeping them within the older D1.
    const double arcRadians = 100.25 / worldState.planetConfiguration.planetRadiusMeters;
    const auto graniteTangent = math::normalizeVector(math::projectOntoTangentPlane(graniteVertexDirection, boundaryDirection));
    const auto startingDirection = math::normalizeVector(math::addVectors(
        math::scaleVector(boundaryDirection, std::cos(arcRadians)), math::scaleVector(graniteTangent, std::sin(arcRadians))
    ));
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
    if (!landAt(simulationEngine, worldState, startingDirection)) {
        return false;
    }
    if (dryParent) {
        if (!simulationEngine.downloadActiveSurfaceStates(surfaceStates) ||
            surfaceStates.size() != engine::gpu::gpuSurfaceTotalCellCount) {
            return false;
        }
        // Keep D0 and D1's canonical substrate metadata but remove the mobile column.
        for (auto& column : std::span(surfaceStates).first(2U * engine::gpu::gpuSurfaceCellsPerDomain)) {
            column.fluidDepthMeters = 0.0f;
            column.depthTemperatureProduct = 0.0f;
            column.depthTemperatureProductLow = 0.0f;
            column.momentumEastMetersSquaredPerSecond = 0.0f;
            column.momentumNorthMetersSquaredPerSecond = 0.0f;
        }
        if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
            return false;
        }
    }
    if (!landAt(simulationEngine, worldState, boundaryDirection, true) ||
        !simulationEngine.downloadActiveSurfaceStates(surfaceStates) ||
        surfaceStates.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        return false;
    }

    const float eastRemainder = simulationEngine.domainShiftRemainderEastMeters()[childDomain];
    const float northRemainder = simulationEngine.domainShiftRemainderNorthMeters()[childDomain];
    const auto graniteSlot = simulation::material::computeGpuMaterialTableIndex(MaterialIdentifier::Granite);
    const auto basaltSlot = simulation::material::computeGpuMaterialTableIndex(MaterialIdentifier::Basalt);
    constexpr auto center = engine::gpu::gpuSurfaceDomainHalfDimension;
    std::uint32_t graniteSamples = 0U;
    std::uint32_t basaltSamples = 0U;
    std::uint32_t mismatches = 0U;
    std::uint32_t wetSamples = 0U;
    for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
        for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
            const auto direction = engine::voxel::convertLocalOffsetToPlanetDirection(
                worldState.surfaceAnchor,
                (static_cast<double>(east) + 0.5 - center) * spacingMeters - eastRemainder,
                (static_cast<double>(north) + 0.5 - center) * spacingMeters - northRemainder
            );
            auto weights = simulation::sphere::locateDelaunayBarycentric(worldState.planetGrid, direction).barycentricWeights;
            std::sort(weights.begin(), weights.end());
            // Ignore sub-meter ties between the FP64 probe and FP32 GPU barycentrics.
            if (weights[2] - weights[1] < 2.0e-6) {
                continue;
            }
            const auto expected = simulation::planet::samplePlanetContinuousAtDirection(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState, direction
            );
            const auto expectedSlot = simulation::material::computeGpuMaterialTableIndex(expected.materialIdentifier);
            graniteSamples += expectedSlot == graniteSlot;
            basaltSamples += expectedSlot == basaltSlot;
            const auto& column = surfaceStates[flatSurfaceIndex(childDomain, east, north)];
            mismatches += column.gpuMaterialIndex != static_cast<float>(expectedSlot);
            wetSamples += column.fluidDepthMeters > 0.0f;
        }
    }
    const bool expectedWetness = dryParent ? wetSamples == 0U : wetSamples == graniteSamples + basaltSamples;
    const bool matches = graniteSamples > 0U && basaltSamples > 0U && mismatches == 0U && expectedWetness;
    std::fprintf(
        matches ? stdout : stderr,
        "[test-gpu] #235 nearby D0 from %s D1: granite=%u basalt=%u mismatches=%u wet=%u (%s)\n",
        dryParent ? "dry" : "wet", graniteSamples, basaltSamples, mismatches, wetSamples, matches ? "PASS" : "FAIL"
    );
    return matches;
}

} // namespace

bool verifyLandingLithology(const render::device::GraphicsDevice& graphicsDevice) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Peridotite;
    configuration.initialMeanTemperatureKelvin = fixtureTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = true;
    configuration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
    auto& initialState = worldState.initialPlanetState;
    initialState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);

    const auto& grid = worldState.planetGrid;
    const auto triangle = simulation::sphere::locateDelaunayBarycentric(grid, {1.0, 0.0, 0.0});
    const auto [firstCell, secondCell, thirdCell] = triangle.vertexCellIndices;
    const auto& directions = grid.cellDirections;
    const auto landingDirection = [&](std::uint32_t dominantCell, std::uint32_t otherCell) {
        return math::normalizeVector(math::addVectors(
            math::addVectors(math::scaleVector(directions[dominantCell], 0.6),
                             math::scaleVector(directions[otherCell], 0.2)),
            math::scaleVector(directions[thirdCell], 0.2)
        ));
    };
    const auto graniteDirection = landingDirection(firstCell, secondCell);
    const auto basaltDirection = landingDirection(secondCell, firstCell);

    std::fill(initialState.cellMaterialIdentifiers.begin(), initialState.cellMaterialIdentifiers.end(), MaterialIdentifier::Basalt);
    std::fill(initialState.chemicalCrustThicknessMeters.begin(), initialState.chemicalCrustThicknessMeters.end(), 500.0);
    std::fill(initialState.crustFelsicFraction.begin(), initialState.crustFelsicFraction.end(), 0.40);
    // At 0.6 / 0.2 / 0.2 on the granite side the interpolated chemistry is 1520 m, 0.64,
    // which would classify as basalt despite the authoritative granite vertex.
    initialState.cellMaterialIdentifiers[firstCell] = MaterialIdentifier::Granite;
    initialState.chemicalCrustThicknessMeters[firstCell] = 2200.0;
    initialState.crustFelsicFraction[firstCell] = 0.80;
    worldState.currentPlanetState = initialState;
    worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, {-1.0, 0.0, 0.0});
    worldState.isSimulationPaused = true;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        std::fprintf(stderr, "[test-gpu] #235 initial GPU upload or readback failed\n");
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> graniteSurface;
    std::vector<engine::gpu::GpuSurfaceCellState> visitedSurface;
    if (!landAt(simulationEngine, worldState, graniteDirection) ||
        !simulationEngine.downloadActiveSurfaceStates(graniteSurface) ||
        graniteSurface.size() != engine::gpu::gpuSurfaceTotalCellCount) {
        return false;
    }
    const bool graniteMatches = checkLandingMaterial(worldState, graniteSurface, MaterialIdentifier::Granite);
    if (!landAt(simulationEngine, worldState, basaltDirection) ||
        !simulationEngine.downloadActiveSurfaceStates(visitedSurface) ||
        visitedSurface.size() != graniteSurface.size()) {
        return false;
    }
    const bool basaltMatches = checkLandingMaterial(worldState, visitedSurface, MaterialIdentifier::Basalt);
    if (!graniteMatches || !basaltMatches) {
        return false;
    }

    // Five subsequent distant departures evict the granite site from the four-slot hot cache.
    constexpr std::array<math::Vector3Double, 4> evictionDirections{{
        {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, -1.0},
    }};
    for (const auto& direction : evictionDirections) {
        if (!landAt(simulationEngine, worldState, direction)) {
            return false;
        }
    }
    if (!landAt(simulationEngine, worldState, graniteDirection) ||
        !simulationEngine.downloadActiveSurfaceStates(visitedSurface)) {
        return false;
    }
    const bool replayMatches = graniteSurface.size() == visitedSurface.size() &&
        std::memcmp(graniteSurface.data(), visitedSurface.data(), graniteSurface.size() * sizeof(graniteSurface.front())) == 0;
    std::fprintf(
        replayMatches ? stdout : stderr,
        "[test-gpu] #235 evicted landing reconstructed all surface cells bit-for-bit: %s\n",
        replayMatches ? "PASS" : "FAIL"
    );
    const auto boundaryDirection = math::normalizeVector(math::addVectors(
        math::addVectors(math::scaleVector(directions[firstCell], 0.45), math::scaleVector(directions[secondCell], 0.45)),
        math::scaleVector(directions[thirdCell], 0.10)
    ));
    if (!replayMatches ||
        !verifyNearbyBoundary(simulationEngine, worldState, boundaryDirection, directions[firstCell], false)) {
        return false;
    }

    // Both controls must travel into an unvisited target so a cached landing cannot bypass the shift.
    simulationEngine.shutdown();
    worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(grid, {-1.0, 0.0, 0.0});
    return simulationEngine.initialize(graphicsDevice, worldState) &&
        simulationEngine.syncCurrentPlanetStateBlocking(worldState) &&
        verifyNearbyBoundary(simulationEngine, worldState, boundaryDirection, directions[firstCell], true);
}

} // namespace derivean::application::test

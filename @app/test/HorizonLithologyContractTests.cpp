// Shared offscreen horizon captures compare lithology, depth-weighted phase and thermal emission across LODs (652 lines).
#include "HorizonLithologyContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>

namespace derivean::application::test {

namespace {

using simulation::material::MaterialIdentifier;
using Pixel = std::array<std::uint8_t, 4>;
// An odd viewport puts the sampled pixel exactly on the inspector's crosshair ray.
constexpr std::uint32_t imageSide = 129U;
constexpr std::uint32_t downloadPixelsPerRow = 128U; // Aligned pitch for a one-pixel download.

struct HorizonCapture {
    Pixel pixel{};
    engine::voxel::VoxelColumnSample column{};
};

int maximumColorDifference(const Pixel& first, const Pixel& second) {
    return std::max({
        std::abs(static_cast<int>(first[0]) - second[0]),
        std::abs(static_cast<int>(first[1]) - second[1]),
        std::abs(static_cast<int>(first[2]) - second[2]),
    });
}

bool captureHorizon(
    const render::device::GraphicsDevice& graphicsDevice,
    render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world,
    SDL_GPUTexture* colorTarget,
    SDL_GPUTexture* depthTarget,
    SDL_GPUTransferBuffer* download,
    HorizonCapture& capture,
    float farPlaneDistance = 750000.0f
) {
    const auto viewProjection = engine::camera::computeReversedZProjectionMatrix(
        world.cameraState.verticalFieldOfViewRadians, 1.0f, 0.08f, farPlaneDistance
    ) * engine::camera::computeCameraViewMatrix(world.cameraState, world.activeViewMode);
    const auto cameraPosition = engine::camera::computeActiveCameraPosition(world.cameraState, world.activeViewMode);
    const auto device = graphicsDevice.deviceHandle();
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        return false;
    }
    if (!renderer.drawWorld(
            commands, colorTarget, depthTarget, {imageSide, imageSide}, simulationEngine, world, viewProjection,
            cameraPosition, {0.0f, 1.0f, 0.0f}
        )) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.resolveHorizonSubmission(commands, false);
        return false;
    }
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.resolveHorizonSubmission(commands, false);
        return false;
    }
    constexpr std::uint32_t centerPixel = imageSide / 2U;
    SDL_GPUTextureRegion source{};
    source.texture = colorTarget;
    source.x = centerPixel;
    source.y = centerPixel;
    source.w = source.h = source.d = 1U;
    SDL_GPUTextureTransferInfo destination{};
    destination.transfer_buffer = download;
    destination.pixels_per_row = downloadPixelsPerRow;
    destination.rows_per_layer = 1U;
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    renderer.resolveHorizonSubmission(commands, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool ready = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!ready) {
        return false;
    }
    const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download, false));
    if (pixels == nullptr) {
        return false;
    }
    std::copy_n(pixels, capture.pixel.size(), capture.pixel.begin());
    SDL_UnmapGPUTransferBuffer(device, download);

    constexpr float pixelCenter = (static_cast<float>(centerPixel) + 0.5f) / static_cast<float>(imageSide);
    capture.column = engine::world::buildFrameDiagnosticReport(
        world, {}, 1.0f, pixelCenter, pixelCenter, 60.0
    ).inspectedVoxelColumn;
    return true;
}

bool verifyDepthWeightedHorizonPhase(
    const render::device::GraphicsDevice& graphicsDevice,
    render::world::WorldRenderer& renderer,
    engine::world::SimulationWorldState& world,
    SDL_GPUTexture* colorTarget,
    SDL_GPUTexture* depthTarget,
    SDL_GPUTransferBuffer* download
) {
    using namespace simulation::math;
    constexpr double liquidTemperatureKelvin = 300.0;
    constexpr double iceTemperatureKelvin = 230.0;
    constexpr double liquidDepthMeters = 2000.0;
    constexpr double iceDepthMeters = 2.0;
    const auto specificEnthalpy = [](double temperatureKelvin) {
        return simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, MaterialIdentifier::Water);
    };
    // At the spherical centroid the three source weights are equal. The resulting phase is liquid,
    // whose specific enthalpy in the catalog rises one equivalent kelvin per kelvin of temperature.
    const double expectedTemperatureKelvin = liquidTemperatureKelvin +
        (2.0 * iceDepthMeters / (liquidDepthMeters + 2.0 * iceDepthMeters)) *
        (specificEnthalpy(iceTemperatureKelvin) - specificEnthalpy(liquidTemperatureKelvin));

    const auto triangle = simulation::sphere::locateDelaunayBarycentric(world.planetGrid, {1.0, 0.0, 0.0});
    const auto& directions = world.planetGrid.cellDirections;
    const auto& corners = triangle.vertexCellIndices;
    const auto centroid = normalizeVector(addVectors(addVectors(directions[corners[0]], directions[corners[1]]),
                                                     directions[corners[2]]));
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, centroid);
    const auto forward = engine::camera::computeSurfaceForwardDirection(world.cameraState);
    constexpr std::array altitudesMeters{55000.0f, 450000.0f};
    constexpr std::size_t waterControl = 0;
    constexpr std::size_t iceControl = 1;
    constexpr std::size_t mixedScene = 2;
    std::array<std::array<HorizonCapture, altitudesMeters.size()>, mixedScene + 1> captures{};

    for (std::size_t sceneIndex = 0; sceneIndex < captures.size(); ++sceneIndex) {
        auto& state = world.initialPlanetState;
        const auto setColumn = [&](std::uint32_t cellIndex, MaterialIdentifier material, double depthMeters, double temperatureKelvin) {
            state.fluidDepthMeters[cellIndex] = depthMeters;
            state.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy(temperatureKelvin);
            state.temperatureKelvin[cellIndex] = temperatureKelvin;
            state.cellMaterialIdentifiers[cellIndex] = material;
            state.solidFraction[cellIndex] = material == MaterialIdentifier::Ice ? 1.0 : 0.0;
            // Hold elevation, normals, lighting and exposure constant between the controls and mixed scene.
            state.bedrockElevationMeters[cellIndex] = world.planetConfiguration.referenceFluidDepthMeters - depthMeters;
        };
        for (std::uint32_t cellIndex = 0; cellIndex < world.planetGrid.totalCellCount; ++cellIndex) {
            if (sceneIndex == iceControl) {
                setColumn(cellIndex, MaterialIdentifier::Ice, iceDepthMeters, iceTemperatureKelvin);
            } else {
                setColumn(cellIndex, MaterialIdentifier::Water, liquidDepthMeters,
                    sceneIndex == waterControl ? expectedTemperatureKelvin : liquidTemperatureKelvin);
            }
        }
        if (sceneIndex == mixedScene) {
            setColumn(corners[1], MaterialIdentifier::Ice, iceDepthMeters, iceTemperatureKelvin);
            setColumn(corners[2], MaterialIdentifier::Ice, iceDepthMeters, iceTemperatureKelvin);
        }
        world.currentPlanetState = state;
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, world) || !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#274 horizon phase upload/readback)\n");
            return false;
        }
        for (std::size_t altitudeIndex = 0; altitudeIndex < altitudesMeters.size(); ++altitudeIndex) {
            world.cameraState.surfacePositionMeters = forward * (altitudesMeters[altitudeIndex] / forward.y);
            if (!captureHorizon(graphicsDevice, renderer, simulationEngine, world, colorTarget, depthTarget,
                                download, captures[sceneIndex][altitudeIndex])) {
                std::fprintf(stderr, "[test-gpu] FAILED (#274 horizon phase render/readback)\n");
                return false;
            }
        }
    }

    bool passed = true;
    for (std::size_t viewIndex = 0; viewIndex < altitudesMeters.size(); ++viewIndex) {
        const auto& water = captures[waterControl][viewIndex];
        const auto& ice = captures[iceControl][viewIndex];
        const auto& mixed = captures[mixedScene][viewIndex];
        const int waterDifference = maximumColorDifference(water.pixel, mixed.pixel);
        const int iceDifference = maximumColorDifference(ice.pixel, mixed.pixel);
        const bool viewPassed =
            water.column.hasValidHit && water.column.materialIdentifier == MaterialIdentifier::Water &&
            ice.column.hasValidHit && ice.column.materialIdentifier == MaterialIdentifier::Ice &&
            mixed.column.hasValidHit && mixed.column.materialIdentifier == MaterialIdentifier::Water &&
            mixed.column.solidFraction == 0.0 &&
            std::abs(mixed.column.temperatureKelvin - expectedTemperatureKelvin) <= 0.02 &&
            maximumColorDifference(water.pixel, ice.pixel) >= 8 && waterDifference <= 1;
        std::printf(
            "[test-gpu] #274 altitude=%.0f km material=%u temperature=%.3f K (expected %.3f K) "
            "mixed pixel distance to water=%d ice=%d (%s)\n",
            altitudesMeters[viewIndex] / 1000.0f, static_cast<unsigned>(mixed.column.materialIdentifier),
            mixed.column.temperatureKelvin, expectedTemperatureKelvin, waterDifference, iceDifference,
            viewPassed ? "PASS" : "FAIL"
        );
        passed = passed && viewPassed;
    }
    return passed;
}


bool verifyInterpolatedHorizonEmission(
    const render::device::GraphicsDevice& graphicsDevice,
    render::world::WorldRenderer& renderer,
    SDL_GPUTexture* colorTarget,
    SDL_GPUTexture* depthTarget,
    SDL_GPUTransferBuffer* download
) {
    using namespace simulation::math;
    constexpr auto thermalMaterial = MaterialIdentifier::SilicateMagma;
    constexpr double coldDepthMeters = 30.0;
    constexpr double hotDepthMeters = 0.1;
    constexpr double coldTemperatureKelvin = 300.0;
    constexpr double hotTemperatureKelvin = 1950.0;
    constexpr double flightTargetNorthMeters = 23500.0; // Beyond the active D3 footprint.
    constexpr float flightHeightMeters = 10000.0f;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.primaryFluidMaterial = thermalMaterial;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.isWalkModeEnabled = false;

    const auto triangle = simulation::sphere::locateDelaunayBarycentric(world.planetGrid, {1.0, 0.0, 0.0});
    const auto& corners = triangle.vertexCellIndices;
    const auto& directions = world.planetGrid.cellDirections;
    const auto hotEdge = addVectors(directions[corners[1]], directions[corners[2]]);
    const double coldSpecificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        coldTemperatureKelvin, thermalMaterial
    );
    const double hotSpecificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        hotTemperatureKelvin, thermalMaterial
    );

    const auto paintColumn = [&](std::uint32_t cellIndex, double depthMeters, double specificEnthalpy,
                                 const simulation::material::PhaseEquilibriumState& phase) {
        auto& state = world.initialPlanetState;
        state.fluidDepthMeters[cellIndex] = depthMeters;
        state.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpy;
        state.bedrockElevationMeters[cellIndex] = world.planetConfiguration.referenceFluidDepthMeters - depthMeters;
        state.temperatureKelvin[cellIndex] = phase.temperatureKelvin;
        state.cellMaterialIdentifiers[cellIndex] = phase.effectiveMaterialIdentifier;
        state.solidFraction[cellIndex] = phase.solidFraction;
    };
    const auto paintUniform = [&](double specificEnthalpy) {
        const auto phase = simulation::material::equilibratePhaseFromEnthalpy(specificEnthalpy, thermalMaterial);
        for (std::uint32_t cellIndex = 0; cellIndex < world.planetGrid.totalCellCount; ++cellIndex) {
            paintColumn(cellIndex, hotDepthMeters, specificEnthalpy, phase);
        }
    };
    const auto coldPhase = simulation::material::equilibratePhaseFromEnthalpy(coldSpecificEnthalpy, thermalMaterial);
    const auto renderColumn = [&](HorizonCapture& capture) {
        world.currentPlanetState = world.initialPlanetState;
        render::simulation::GpuSimulationEngine simulation;
        return simulation.initialize(graphicsDevice, world) &&
            simulation.syncCurrentPlanetStateBlocking(world) &&
            captureHorizon(graphicsDevice, renderer, simulation, world, colorTarget, depthTarget, download, capture);
    };

    // The radial rays use the same centroid midway through the 350–400 km parent blend
    // and on both sides of the N=2/N=1 mesh exchange. Fly samples near the hot edge.
    constexpr std::array heightsMeters{375000.0f, 399999.5f, 400000.5f, flightHeightMeters};
    std::array<HorizonCapture, heightsMeters.size()> mixedCaptures{};
    bool passed = true;
    for (std::size_t viewIndex = 0; viewIndex < heightsMeters.size(); ++viewIndex) {
        const float altitudeMeters = heightsMeters[viewIndex];
        const bool flightView = altitudeMeters == flightHeightMeters;
        const double coldWeight = flightView ? 0.005 : 1.0 / 3.0;
        const auto targetDirection = normalizeVector(addVectors(
            scaleVector(directions[corners[0]], coldWeight), scaleVector(hotEdge, 0.5 * (1.0 - coldWeight))
        ));
        world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, targetDirection);
        world.cameraState.surfaceYawRadians = 0.0f;
        world.cameraState.surfacePitchRadians = -1.57079632679f;
        if (flightView) {
            const auto eyeGroundDirection = engine::voxel::convertLocalOffsetToPlanetDirection(
                world.surfaceAnchor, 0.0, -flightTargetNorthMeters
            );
            world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, eyeGroundDirection);
            const double radiusMeters = world.planetConfiguration.planetRadiusMeters;
            const double targetEast = radiusMeters * computeDotProduct(targetDirection, world.surfaceAnchor.eastAxis);
            const double targetNorth = radiusMeters * computeDotProduct(targetDirection, world.surfaceAnchor.northAxis);
            if (std::max(std::abs(targetEast), std::abs(targetNorth)) <=
                engine::gpu::gpuSurfaceHorizonClipHalfExtentMeters) {
                std::fprintf(stderr, "[test-gpu] #305 flight target falls inside D3\n");
                return false;
            }
            const double targetUp =
                radiusMeters * (computeDotProduct(targetDirection, world.surfaceAnchor.upAxis) - 1.0);
            world.cameraState.surfaceYawRadians = static_cast<float>(std::atan2(targetEast, targetNorth));
            world.cameraState.surfacePitchRadians = static_cast<float>(std::atan2(
                targetUp - altitudeMeters, std::hypot(targetEast, targetNorth)
            ));
            world.cameraState.surfacePositionMeters = {0.0f, altitudeMeters, 0.0f};
        } else {
            const auto forward = engine::camera::computeSurfaceForwardDirection(world.cameraState);
            world.cameraState.surfacePositionMeters = forward * (altitudeMeters / forward.y);
        }

        paintUniform(hotSpecificEnthalpy);
        paintColumn(corners[0], coldDepthMeters, coldSpecificEnthalpy, coldPhase);
        auto& mixed = mixedCaptures[viewIndex];
        if (!renderColumn(mixed)) {
            return false;
        }
        // Ground truth comes from the committed GPU readback, with independently known
        // barycentric coordinates and source column amounts in this fixture.
        const auto observed = simulation::planet::samplePlanetContinuousAtDirection(
            world.planetGrid, world.planetConfiguration, world.currentPlanetState, targetDirection
        );
        const double coldWeightedDepth = coldWeight * coldDepthMeters;
        const double hotWeightedDepth = (1.0 - coldWeight) * hotDepthMeters;
        const double expectedSpecificEnthalpy =
            (coldWeightedDepth * coldSpecificEnthalpy + hotWeightedDepth * hotSpecificEnthalpy) /
            (coldWeightedDepth + hotWeightedDepth);

        HorizonCapture matchedReference{};
        paintUniform(expectedSpecificEnthalpy);
        if (!renderColumn(matchedReference)) {
            return false;
        }
        HorizonCapture hotReference{};
        paintUniform(hotSpecificEnthalpy);
        if (!renderColumn(hotReference)) {
            return false;
        }

        // One channel level allows display quantization. The hot control proves the center
        // pixel reaches the horizon rather than the black sky or an occluding foreground.
        const int matchedDifference = maximumColorDifference(mixed.pixel, matchedReference.pixel);
        const int hotDifference = maximumColorDifference(mixed.pixel, hotReference.pixel);
        const bool sampleMatches = std::abs(observed.specificEnthalpyEquivalentKelvin - expectedSpecificEnthalpy) <= 0.1;
        // The glancing flight ray is more sensitive to the inspector's finite hit interval
        // near the cold corner. The radial rays have a much smaller temperature error.
        const double inspectorToleranceKelvin = flightView ? 1.0 : 0.1;
        const bool inspectorMatches = mixed.column.hasValidHit &&
            std::abs(mixed.column.temperatureKelvin - observed.temperatureKelvin) <= inspectorToleranceKelvin;
        const bool viewPassed = sampleMatches && inspectorMatches && matchedDifference <= 1 && hotDifference >= 16;
        std::printf(
            "[test-gpu] #305 height=%.1f m committed sample %.3f K (inspector %.3f K)"
            " / enthalpy %.3f vs %.3f K-equivalent"
            " | matched pixel delta=%d hot pixel delta=%d (%s)\n",
            altitudeMeters, observed.temperatureKelvin, mixed.column.temperatureKelvin,
            observed.specificEnthalpyEquivalentKelvin,
            expectedSpecificEnthalpy, matchedDifference, hotDifference, viewPassed ? "PASS" : "FAIL"
        );
        passed = passed && viewPassed;
    }
    constexpr std::size_t coarseViewIndex = 2U;
    const auto& coarsePixel = mixedCaptures[coarseViewIndex].pixel;
    const int subdivisionDifference = std::max(
        maximumColorDifference(mixedCaptures[0].pixel, coarsePixel),
        maximumColorDifference(mixedCaptures[1].pixel, coarsePixel)
    );
    std::printf("[test-gpu] #305 N=2 blend and boundary versus N=1 max center pixel delta=%d\n",
        subdivisionDifference);
    return passed && subdivisionDifference <= 1;
}

bool verifyMoltenHorizonEmission(
    const render::device::GraphicsDevice& graphicsDevice,
    render::world::WorldRenderer& renderer,
    engine::world::SimulationWorldState& world,
    SDL_GPUTexture* colorTarget,
    SDL_GPUTexture* depthTarget,
    SDL_GPUTransferBuffer* download
) {
    constexpr double temperatureKelvin = 1800.0;
    const auto moltenGranite = simulation::material::makeMoltenMaterial(MaterialIdentifier::Granite);
    world.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Granite;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    auto& initialState = world.initialPlanetState;
    initialState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    const double depthMeters = world.planetConfiguration.referenceFluidDepthMeters;
    const double columnEnthalpy = depthMeters * simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        temperatureKelvin, MaterialIdentifier::Granite
    );
    std::ranges::fill(initialState.bedrockElevationMeters, 0.0);
    std::ranges::fill(initialState.fluidDepthMeters, depthMeters);
    std::ranges::fill(initialState.depthTemperatureProduct, columnEnthalpy);
    std::ranges::fill(initialState.temperatureKelvin, temperatureKelvin);
    std::ranges::fill(initialState.solidFraction, 0.0);
    std::ranges::fill(initialState.cellMaterialIdentifiers, moltenGranite);
    initialState.surfaceAtmosphericPressurePascals = 0.0;
    world.currentPlanetState = initialState;
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, {1.0, 0.0, 0.0});

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world) || !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#332 molten sphere fixture upload)\n");
        return false;
    }

    const float planetRadiusMeters = static_cast<float>(world.planetConfiguration.planetRadiusMeters);
    constexpr float sixtyDegreesRadians = std::numbers::pi_v<float> / 3.0f;
    constexpr float fortyFiveDegreesRadians = std::numbers::pi_v<float> / 4.0f;
    constexpr float orbitalAltitudeMeters = 10000000.0f;
    constexpr float blendAltitudeMeters = 65000.0f;
    const float farPlaneMeters = orbitalAltitudeMeters + 2.0f * planetRadiusMeters;
    const auto capture = [&](HorizonCapture& observation, float farPlane = 750000.0f) {
        return captureHorizon(graphicsDevice, renderer, simulationEngine, world, colorTarget, depthTarget,
                              download, observation, farPlane);
    };
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.isWalkModeEnabled = false;
    world.cameraState.surfaceYawRadians = std::numbers::pi_v<float> / 2.0f;
    const auto captureFromSurfaceFrame = [&](float angleRadians, float cameraHeightMeters, bool useVerticalRay,
                                             HorizonCapture& observation) {
        const float targetEastMeters = planetRadiusMeters * std::sin(angleRadians);
        const float targetUpMeters = planetRadiusMeters * (std::cos(angleRadians) - 1.0f);
        // The translated vertical ray holds the renderer's blend height fixed even off-axis.
        const float cameraEastMeters = useVerticalRay ? targetEastMeters : 0.0f;
        world.cameraState.surfacePositionMeters = {cameraEastMeters, cameraHeightMeters, 0.0f};
        world.cameraState.surfacePitchRadians = std::atan2(targetUpMeters - cameraHeightMeters,
                                                           targetEastMeters - cameraEastMeters);
        return capture(observation, farPlaneMeters);
    };
    HorizonCapture flightOverAnchor;
    HorizonCapture flightSixtyDegrees;
    HorizonCapture blendOverAnchor;
    HorizonCapture blendFortyFiveDegrees;
    if (!captureFromSurfaceFrame(0.0f, orbitalAltitudeMeters, false, flightOverAnchor) ||
        !captureFromSurfaceFrame(sixtyDegreesRadians, orbitalAltitudeMeters, false, flightSixtyDegrees) ||
        !captureFromSurfaceFrame(0.0f, blendAltitudeMeters, true, blendOverAnchor) ||
        !captureFromSurfaceFrame(fortyFiveDegreesRadians, blendAltitudeMeters, true, blendFortyFiveDegrees)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#332 molten horizon readback): %s\n", SDL_GetError());
        return false;
    }

    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    world.cameraState.orbitalElevationRadians = 0.0f;
    world.cameraState.orbitalDistanceUnits = engine::globe::orbitalGlobeRenderRadius *
        (1.0f + orbitalAltitudeMeters / planetRadiusMeters);
    world.cameraState.orbitalAzimuthRadians = 0.0f;
    HorizonCapture orbitOverAnchor;
    HorizonCapture orbitSixtyDegrees;
    const bool capturedAnchorInOrbit = capture(orbitOverAnchor);
    world.cameraState.orbitalAzimuthRadians = -sixtyDegreesRadians;
    if (!capturedAnchorInOrbit || !capture(orbitSixtyDegrees)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#332 molten orbit readback): %s\n", SDL_GetError());
        return false;
    }

    const int orbitalVariation = maximumColorDifference(orbitOverAnchor.pixel, orbitSixtyDegrees.pixel);
    const int flightVariation = maximumColorDifference(flightOverAnchor.pixel, flightSixtyDegrees.pixel);
    const int flightToOrbit = maximumColorDifference(flightOverAnchor.pixel, orbitOverAnchor.pixel);
    const int blendVariation = maximumColorDifference(blendOverAnchor.pixel, blendFortyFiveDegrees.pixel);
    const int retainedContrast = maximumColorDifference(blendOverAnchor.pixel, orbitOverAnchor.pixel);
    // At these footprints the shader filters out grain. Permit one 8-bit display code for rounding.
    // The bright controls prevent a missing draw from appearing to match across views.
    const bool passed = std::max({orbitOverAnchor.pixel[0], orbitOverAnchor.pixel[1], orbitOverAnchor.pixel[2]}) > 150 &&
        std::max({blendOverAnchor.pixel[0], blendOverAnchor.pixel[1], blendOverAnchor.pixel[2]}) > 100 &&
        orbitalVariation <= 1 && flightVariation <= 1 && flightToOrbit <= 1 && blendVariation <= 1 && retainedContrast > 5;
    std::printf(
        "[test-gpu] #332 molten sphere max channel deltas: orbit 0/60=%d, flight 0/60=%d, flight/orbit=%d, "
        "blend 0/45=%d, blend/orbit=%d (%s)\n",
        orbitalVariation, flightVariation, flightToOrbit, blendVariation, retainedContrast, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifyHorizonLithology(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::math;
    constexpr double temperatureKelvin = 700.0;
    constexpr double altitudeMeters = 60000.0; // Beyond the local voxel rendering ceiling.
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.initialMeanTemperatureKelvin = temperatureKelvin;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    const auto triangle = simulation::sphere::locateDelaunayBarycentric(world.planetGrid, {1.0, 0.0, 0.0});
    const auto& cellDirections = world.planetGrid.cellDirections;
    const auto& first = cellDirections[triangle.vertexCellIndices[0]];
    const auto& second = cellDirections[triangle.vertexCellIndices[1]];
    const auto& third = cellDirections[triangle.vertexCellIndices[2]];
    world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(world.planetGrid, normalizeVector(addVectors(first, second)));
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.cameraState.isWalkModeEnabled = false;
    world.cameraState.surfacePitchRadians = -1.55f;

    const auto device = graphicsDevice.deviceHandle();
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = colorInformation.height = imageSide;
    colorInformation.layer_count_or_depth = colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> colorTarget(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depthTarget(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture
    );
    SDL_GPUTransferBufferCreateInfo transferInformation{};
    transferInformation.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD;
    transferInformation.size = downloadPixelsPerRow * static_cast<std::uint32_t>(Pixel{}.size());
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer
    );
    render::world::WorldRenderer renderer;
    if (!colorTarget || !depthTarget || !download || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] #147 horizon render targets failed: %s\n", SDL_GetError());
        return false;
    }

    constexpr std::size_t graniteScene = 0;
    constexpr std::size_t basaltScene = 1;
    constexpr std::size_t rockBoundaryScene = 2;
    constexpr std::size_t waterScene = 3;
    constexpr std::size_t iceBoundaryScene = 4;
    std::array<std::array<HorizonCapture, 2>, iceBoundaryScene + 1> captures{};
    for (std::size_t sceneIndex = 0; sceneIndex < captures.size(); ++sceneIndex) {
        auto& initialState = world.initialPlanetState;
        auto& materials = initialState.cellMaterialIdentifiers;
        if (sceneIndex < waterScene) {
            const auto background = sceneIndex == graniteScene ? MaterialIdentifier::Granite : MaterialIdentifier::Basalt;
            std::fill(materials.begin(), materials.end(), background);
            if (sceneIndex == rockBoundaryScene) {
                materials[triangle.vertexCellIndices[0]] = MaterialIdentifier::Granite;
            }
        } else if (sceneIndex == waterScene) {
            world.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Water;
            world.planetConfiguration.initialMeanTemperatureKelvin = 400.0;
            initialState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        } else {
            // The dominant corner is ice, but warmer water at the other two corners
            // raises the weighted column enthalpy above the liquidus.
            constexpr double iceTemperatureKelvin = 250.0;
            const auto iceCell = triangle.vertexCellIndices[0];
            materials[iceCell] = MaterialIdentifier::Ice;
            initialState.temperatureKelvin[iceCell] = iceTemperatureKelvin;
            initialState.solidFraction[iceCell] = 1.0;
            initialState.depthTemperatureProduct[iceCell] = initialState.fluidDepthMeters[iceCell] *
                simulation::material::computeSpecificEnthalpyEquivalentKelvin(iceTemperatureKelvin, MaterialIdentifier::Water);
        }
        world.currentPlanetState = world.initialPlanetState;
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, world) || !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
            std::fprintf(stderr, "[test-gpu] #147 horizon fixture GPU upload/readback failed\n");
            return false;
        }
        for (std::size_t viewIndex = 0; viewIndex < captures[sceneIndex].size(); ++viewIndex) {
            // Aim well inside opposite sides of the same triangle's material boundary.
            const double firstWeight = viewIndex == 0 ? 0.55 : 0.30;
            const auto viewDirection = normalizeVector(addVectors(
                addVectors(scaleVector(first, firstWeight), scaleVector(second, 0.85 - firstWeight)),
                scaleVector(third, 0.15)
            ));
            const double cameraRadius = world.planetConfiguration.planetRadiusMeters + altitudeMeters;
            world.cameraState.surfacePositionMeters = {
                static_cast<float>(cameraRadius * computeDotProduct(viewDirection, world.surfaceAnchor.eastAxis)),
                static_cast<float>(cameraRadius * computeDotProduct(viewDirection, world.surfaceAnchor.upAxis) -
                    world.planetConfiguration.planetRadiusMeters),
                static_cast<float>(-cameraRadius * computeDotProduct(viewDirection, world.surfaceAnchor.northAxis)),
            };
            if (!captureHorizon(graphicsDevice, renderer, simulationEngine, world,
                    colorTarget.get(), depthTarget.get(), download.get(), captures[sceneIndex][viewIndex])) {
                std::fprintf(stderr, "[test-gpu] #147 horizon capture failed: %s\n", SDL_GetError());
                return false;
            }
        }
    }

    bool passed = true;
    for (std::size_t viewIndex = 0; viewIndex < captures[graniteScene].size(); ++viewIndex) {
        const auto& granite = captures[graniteScene][viewIndex];
        const auto& basalt = captures[basaltScene][viewIndex];
        const auto& boundary = captures[rockBoundaryScene][viewIndex];
        const auto& expected = captures[viewIndex][viewIndex];
        const auto expectedMaterial = viewIndex == 0 ? MaterialIdentifier::Granite : MaterialIdentifier::Basalt;
        const int uniformDifference = maximumColorDifference(granite.pixel, basalt.pixel);
        const int boundaryDifference = maximumColorDifference(expected.pixel, boundary.pixel);
        // Texture and readback use the same camera and geometry. Allow one channel count for rounding.
        const bool colorsMatch = uniformDifference >= 8 && boundaryDifference <= 1;
        const auto reportsMaterial = [temperatureKelvin](const HorizonCapture& observation, MaterialIdentifier material) {
            const auto& column = observation.column;
            return column.hasValidHit && column.materialIdentifier == material && column.solidFraction == 1.0 &&
                std::abs(column.temperatureKelvin - temperatureKelvin) < 0.01;
        };
        const bool inspectorMatches = reportsMaterial(granite, MaterialIdentifier::Granite) &&
            reportsMaterial(basalt, MaterialIdentifier::Basalt) && reportsMaterial(boundary, expectedMaterial);
        std::printf(
            "[test-gpu] #147 horizon lithology side=%zu uniform color delta=%d boundary delta=%d "
            "material slots granite=%u basalt=%u boundary=%u temperature=%.3f K (%s)\n",
            viewIndex, uniformDifference, boundaryDifference,
            static_cast<unsigned>(granite.column.materialIdentifier),
            static_cast<unsigned>(basalt.column.materialIdentifier),
            static_cast<unsigned>(boundary.column.materialIdentifier),
            boundary.column.temperatureKelvin,
            colorsMatch && inspectorMatches ? "PASS" : "FAIL"
        );
        passed = passed && colorsMatch && inspectorMatches;
    }
    const auto& water = captures[waterScene][0];
    const auto& melt = captures[iceBoundaryScene][0];
    const auto& meltColumn = melt.column;
    const int meltColorDifference = maximumColorDifference(water.pixel, melt.pixel);
    constexpr double liquidusKelvin = 273.15; // Pure water in the production material catalog.
    const bool phaseMatches = water.column.hasValidHit && water.column.materialIdentifier == MaterialIdentifier::Water &&
        meltColumn.hasValidHit && meltColumn.materialIdentifier == MaterialIdentifier::Water &&
        meltColumn.temperatureKelvin > liquidusKelvin && meltColumn.temperatureKelvin < 300.0 &&
        meltColumn.solidFraction == 0.0 && meltColorDifference <= 1;
    std::printf(
        "[test-gpu] #147 ice-dominant boundary: material slot=%u temperature=%.3f K solid=%.4f "
        "color delta from water=%d (%s)\n",
        static_cast<unsigned>(meltColumn.materialIdentifier), meltColumn.temperatureKelvin,
        meltColumn.solidFraction, meltColorDifference, phaseMatches ? "PASS" : "FAIL"
    );
    const bool depthWeightedPhaseMatches = verifyDepthWeightedHorizonPhase(
        graphicsDevice, renderer, world, colorTarget.get(), depthTarget.get(), download.get()
    );
    const bool interpolatedEmissionMatches = verifyInterpolatedHorizonEmission(
        graphicsDevice, renderer, colorTarget.get(), depthTarget.get(), download.get()
    );
    const bool moltenHorizonMatches = verifyMoltenHorizonEmission(
        graphicsDevice, renderer, world, colorTarget.get(), depthTarget.get(), download.get()
    );
    return passed && phaseMatches && depthWeightedPhaseMatches && interpolatedEmissionMatches && moltenHorizonMatches;
}

} // namespace derivean::application::test

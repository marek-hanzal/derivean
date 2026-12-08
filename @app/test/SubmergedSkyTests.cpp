#include "gpu/type/GpuSurfaceCellState.hpp"
#include "GpuContractTests.hpp"
#include "OrbitalFrameCapture.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::application::test {

namespace {

constexpr std::uint32_t imageSize = 257U;
constexpr int backgroundSampleOffset = 31;
constexpr float waterTemperatureKelvin = 300.0f;

bool prepareWater(
    render::simulation::GpuSimulationEngine& simulationEngine,
    float planetReferenceDepthMeters,
    float northSlope
) {
    std::vector<engine::gpu::GpuSurfaceCellState> surface;
    if (!simulationEngine.downloadActiveSurfaceStates(surface)) {
        return false;
    }
    const float waterMaterial = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(simulation::material::MaterialIdentifier::Water)
    );
    const float waterSpecificEnthalpy = static_cast<float>(simulation::material::computeSpecificEnthalpyEquivalentKelvin(
        waterTemperatureKelvin, simulation::material::MaterialIdentifier::Water
    ));
    constexpr auto domainDimension = engine::gpu::gpuSurfaceDomainDimension;
    constexpr float fineSpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[0];
    constexpr std::size_t domainCellCount = domainDimension * domainDimension;
    for (std::size_t domain = 0; domain < engine::gpu::gpuSurfaceDomainReferenceDepthMeters.size(); ++domain) {
        const float waterDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        auto cells = std::span(surface).subspan(domain * domainCellCount, domainCellCount);
        for (std::size_t cellIndex = 0; cellIndex < cells.size(); ++cellIndex) {
            auto& cell = cells[cellIndex];
            cell = {};
            cell.fluidDepthMeters = waterDepthMeters;
            cell.temperatureKelvin = waterTemperatureKelvin;
            cell.depthTemperatureProduct = waterDepthMeters * waterSpecificEnthalpy;
            cell.gpuMaterialIndex = waterMaterial;
            cell.thermodynamicMaterialIndex = waterMaterial;
            cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
            if (domain == 0) {
                // Shared corners have zero elevation at north=0 and slope northSlope on the next face.
                const float row = static_cast<float>(cellIndex / domainDimension) - domainDimension / 2.0f;
                cell.bedrockElevationMeters = 2.0f * northSlope * fineSpacingMeters * std::max(0.0f, row);
            }
        }
    }
    return simulationEngine.uploadSurfaceStatesBlocking(surface);
}

int readBrightness(const std::vector<std::uint8_t>& image, int horizontalPixelOffset) {
    const std::size_t offset = (imageSize / 2 * imageSize + imageSize / 2 + horizontalPixelOffset) * 4U;
    return (static_cast<int>(image[offset]) + image[offset + 1U] + image[offset + 2U]) / 3;
}

} // namespace

bool verifySubmergedSkyRefraction(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    auto& camera = world.cameraState;
    camera.isWalkModeEnabled = true;
    camera.surfaceYawRadians = 0.0f;
    camera.verticalFieldOfViewRadians = std::numbers::pi_v<float> / 6.0f;

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    OrbitalFrameCapture capture(graphicsDevice, imageSize, imageSize);
    const float planetReferenceDepthMeters = static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);
    if (!simulationEngine.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice) || !capture.isReady() ||
        !prepareWater(simulationEngine, planetReferenceDepthMeters, 0.0f)) {
        return false;
    }

    constexpr float radiansPerDegree = std::numbers::pi_v<float> / 180.0f;
    constexpr float airSunZenithRadians = 30.0f * radiansPerDegree;
    // Snell's law at n=1.333 gives 22.030 degrees from zenith for the controlled incident beam.
    constexpr float waterSunZenithRadians = 22.030f * radiansPerDegree;
    const glm::vec3 sunDirection{0.0f, std::cos(airSunZenithRadians), -std::sin(airSunZenithRadians)};
    std::vector<std::uint8_t> image;
    float cameraNorthMeters = 0.0f;
    const auto sample = [&](float zenithRadians, float depthMeters, glm::vec3 lightingDirection,
                            std::array<int, 2>& brightness) {
        camera.surfacePositionMeters = {0.0f, -depthMeters, -cameraNorthMeters};
        camera.surfacePitchRadians = std::numbers::pi_v<float> / 2.0f - zenithRadians;
        if (!capture.capture(renderer, simulationEngine, world, lightingDirection, 1.0f, image)) {
            return false;
        }
        brightness[0] = readBrightness(image, 0);
        brightness[1] = std::max(readBrightness(image, backgroundSampleOffset),
                                 readBrightness(image, -backgroundSampleOffset));
        return true;
    };

    // The center ray reaches a flat sheet at the shipping 8 cm near plane at this vertical depth.
    const float clipBoundaryDepthMeters = 0.08f * std::cos(waterSunZenithRadians);
    constexpr float clearanceMeters = 0.002f;
    std::array<int, 2> aboveWater{}, threeMillimetersDeep{}, unbentDirection{}, clipped{}, drawn{};
    if (!sample(airSunZenithRadians, -0.02f, sunDirection, aboveWater) ||
        !sample(waterSunZenithRadians, 0.003f, sunDirection, threeMillimetersDeep) ||
        !sample(airSunZenithRadians, 0.003f, sunDirection, unbentDirection) ||
        !sample(waterSunZenithRadians, clipBoundaryDepthMeters - clearanceMeters, sunDirection, clipped) ||
        !sample(waterSunZenithRadians, clipBoundaryDepthMeters + clearanceMeters, sunDirection, drawn)) {
        return false;
    }

    // A grazing source tests whether the critical-angle guard rejects instead of clamping to the horizon.
    // These samples lie 0.1 degrees outside the water's 48.61 degree critical angle.
    constexpr float reflectedZenithRadians = 48.71f * radiansPerDegree;
    constexpr float horizonZenithRadians = std::numbers::pi_v<float> / 2.0f;
    const glm::vec3 facingSun{0.0f, 0.0f, -1.0f};
    const glm::vec3 oppositeSun{0.0f, facingSun.y, -facingSun.z};
    std::array<int, 2> dryFacing{}, dryOpposite{}, shallowFacing{}, shallowOpposite{}, deepFacing{}, deepOpposite{};
    if (!sample(horizonZenithRadians, -0.02f, facingSun, dryFacing) ||
        !sample(horizonZenithRadians, -0.02f, oppositeSun, dryOpposite) ||
        !sample(reflectedZenithRadians, 0.003f, facingSun, shallowFacing) ||
        !sample(reflectedZenithRadians, 0.15f, facingSun, deepFacing) ||
        !sample(reflectedZenithRadians, 0.003f, oppositeSun, shallowOpposite) ||
        !sample(reflectedZenithRadians, 0.15f, oppositeSun, deepOpposite)) {
        return false;
    }

    // The camera is under a flat face but the ray strikes the neighboring sloped face.
    constexpr float northSlope = 0.125f;
    cameraNorthMeters = -0.010f;
    const float slopeRadians = std::atan(northSlope);
    constexpr float waterToAirIndexRatio = 1.333f;
    const float slopedAirZenithRadians =
        std::asin(waterToAirIndexRatio * std::sin(waterSunZenithRadians + slopeRadians)) - slopeRadians;
    const glm::vec3 slopedSun{0.0f, std::cos(slopedAirZenithRadians), -std::sin(slopedAirZenithRadians)};
    const float slopedClipDepthMeters = clipBoundaryDepthMeters -
        northSlope * (cameraNorthMeters + 0.08f * std::sin(waterSunZenithRadians));
    std::array<int, 2> slopedClipped{}, slopedDrawn{};
    if (!prepareWater(simulationEngine, planetReferenceDepthMeters, northSlope) ||
        !sample(waterSunZenithRadians, slopedClipDepthMeters - clearanceMeters, slopedSun, slopedClipped) ||
        !sample(waterSunZenithRadians, slopedClipDepthMeters + clearanceMeters, slopedSun, slopedDrawn)) {
        return false;
    }

    // A falling face can refract toward a Sun that is already below the planetary horizon.
    constexpr float fallingNorthSlope = -0.6f;
    constexpr float hiddenSunZenithRadians = 100.0f * radiansPerDegree;
    const float outwardTiltRadians = std::atan(-fallingNorthSlope);
    const float hiddenRayZenithRadians = outwardTiltRadians +
        std::asin(std::sin(hiddenSunZenithRadians - outwardTiltRadians) / waterToAirIndexRatio);
    const float hiddenRayDepthMeters = 0.075f * std::cos(hiddenRayZenithRadians) -
        fallingNorthSlope * (cameraNorthMeters + 0.075f * std::sin(hiddenRayZenithRadians));
    const glm::vec3 hiddenSun{0.0f, std::cos(hiddenSunZenithRadians), -std::sin(hiddenSunZenithRadians)};
    std::array<int, 2> hidden{};
    if (!prepareWater(simulationEngine, planetReferenceDepthMeters, fallingNorthSlope) ||
        !sample(hiddenRayZenithRadians, hiddenRayDepthMeters, hiddenSun, hidden)) {
        return false;
    }

    // Quantized brightness contrasts isolate the disc or a directional leak from broad bulk colour.
    const auto discVisible = [](const std::array<int, 2>& brightness) { return brightness[0] - brightness[1] > 45; };
    const bool passed = discVisible(aboveWater) && discVisible(threeMillimetersDeep) &&
                        !discVisible(unbentDirection) && discVisible(clipped) && discVisible(drawn) &&
                        std::abs(clipped[0] - drawn[0]) <= 3 && std::abs(clipped[1] - drawn[1]) <= 3 &&
                        discVisible(slopedClipped) && discVisible(slopedDrawn) &&
                        std::abs(slopedClipped[0] - slopedDrawn[0]) <= 3 &&
                        std::abs(slopedClipped[1] - slopedDrawn[1]) <= 3 &&
                        dryFacing[0] - dryOpposite[0] > 45 &&
                        std::abs(shallowFacing[0] - shallowOpposite[0]) <= 2 &&
                        std::abs(deepFacing[0] - deepOpposite[0]) <= 2 && hidden[0] == 0;
    std::printf(
        "[test-gpu] #294 underwater Sun (center/background, 8 bit): dry=%d/%d, refracted=%d/%d, unbent=%d/%d, "
        "near=%d/%d, far=%d/%d; adjacent slope near=%d/%d, far=%d/%d; beyond critical angle (facing/opposite): dry=%d/%d, "
        "near=%d/%d, far=%d/%d; hidden sun=%d (%s)\n",
        aboveWater[0], aboveWater[1], threeMillimetersDeep[0], threeMillimetersDeep[1],
        unbentDirection[0], unbentDirection[1], clipped[0], clipped[1], drawn[0], drawn[1],
        slopedClipped[0], slopedClipped[1], slopedDrawn[0], slopedDrawn[1],
        dryFacing[0], dryOpposite[0], shallowFacing[0], shallowOpposite[0], deepFacing[0], deepOpposite[0],
        hidden[0], passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test

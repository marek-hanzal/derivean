#include "GpuContractTests.hpp"
#include "OrbitalFrameCapture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

std::size_t countChangedColorPixels(
    const std::vector<std::uint8_t>& first,
    const std::vector<std::uint8_t>& second
) {
    // Allow two encoded color levels for rasterization and display quantization.
    constexpr int colorTolerance = 2;
    std::size_t changedPixels = 0;
    for (std::size_t offset = 0; offset < first.size(); offset += 4) {
        if (std::abs(first[offset] - second[offset]) > colorTolerance ||
            std::abs(first[offset + 1] - second[offset + 1]) > colorTolerance ||
            std::abs(first[offset + 2] - second[offset + 2]) > colorTolerance) {
            ++changedPixels;
        }
    }
    return changedPixels;
}

} // namespace

bool verifySurfaceMaterialGrain(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::gpu;
    using namespace simulation::material;
    constexpr std::uint32_t imageSide = 512;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    const auto sunDirection = glm::normalize(glm::vec3{0.39f, 0.87f, 0.29f});

    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    const OrbitalFrameCapture capture(graphicsDevice, imageSide, imageSide);
    if (!capture.isReady() || !simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] #321 could not initialize surface capture: %s\n", SDL_GetError());
        return false;
    }
    // Initialization probes the original terrain and can raise the camera before the flat fixture is uploaded.
    world.cameraState.surfacePositionMeters = {0.125f, 2.0f, 0.125f};
    world.cameraState.surfacePitchRadians = -1.55f;
    world.cameraState.verticalFieldOfViewRadians = 0.6f;

    std::vector<GpuSurfaceCellState> surface(gpuSurfaceTotalCellCount);
    const auto uploadSurface = [&](MaterialIdentifier material, float waveAmplitudeMeters) {
        constexpr float temperatureKelvin = 300.0f;
        constexpr float wavelengthMeters = 1.0f;
        const auto materialIndex = static_cast<float>(computeGpuMaterialTableIndex(material));
        const auto specificEnthalpy =
            static_cast<float>(computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, material));
        const float solidFraction = material == MaterialIdentifier::Granite ? 1.0f : 0.0f;
        for (std::uint32_t domain = 0; domain < gpuSurfaceDomainCount; ++domain) {
            for (std::uint32_t index = 0; index < gpuSurfaceCellsPerDomain; ++index) {
                const float eastMeters =
                    (static_cast<float>(index % gpuSurfaceDomainDimension) + 0.5f -
                        static_cast<float>(gpuSurfaceDomainHalfDimension)) *
                    gpuSurfaceDomainSpacingMeters[domain];
                // Put the wave in resident D0 water depth over the same flat bedrock.
                const float waveHeightMeters = domain == 0
                    ? waveAmplitudeMeters * std::sin(2.0f * std::numbers::pi_v<float> * eastMeters / wavelengthMeters)
                    : 0.0f;
                auto& cell = surface[domain * gpuSurfaceCellsPerDomain + index];
                cell.fluidDepthMeters = gpuSurfaceDomainReferenceDepthMeters[domain] + waveHeightMeters;
                cell.depthTemperatureProduct = cell.fluidDepthMeters * specificEnthalpy;
                cell.temperatureKelvin = temperatureKelvin;
                cell.solidFraction = solidFraction;
                cell.gpuMaterialIndex = materialIndex;
                cell.thermalColumnDepthMeters = static_cast<float>(world.planetConfiguration.referenceFluidDepthMeters);
            }
        }
        return simulation.uploadSurfaceStatesBlocking(surface);
    };

    const auto captureAtGrainOrigin = [&](double eastMeters, std::vector<std::uint8_t>& image) {
        // Change the position sampled by the decorative grain while holding geometry, camera and sunlight fixed.
        world.surfaceAnchor.grainOriginEastMeters = eastMeters;
        world.surfaceAnchor.grainOriginNorthMeters = 7.0;
        return capture.capture(renderer, simulation, world, sunDirection, 1.0f, image);
    };
    const auto capturePair = [&](std::vector<std::uint8_t>& first, std::vector<std::uint8_t>& second) {
        return captureAtGrainOrigin(2.0, first) && captureAtGrainOrigin(13.375, second);
    };
    std::vector<std::uint8_t> water, shiftedWater, wave, shiftedWave, granite, shiftedGranite;
    if (!uploadSurface(MaterialIdentifier::Water, 0.0f) || !capturePair(water, shiftedWater) ||
        !uploadSurface(MaterialIdentifier::Water, 0.125f) || !capturePair(wave, shiftedWave) ||
        !uploadSurface(MaterialIdentifier::Granite, 0.0f) || !capturePair(granite, shiftedGranite)) {
        std::fprintf(stderr, "[test-gpu] #321 surface upload or capture failed: %s\n", SDL_GetError());
        return false;
    }

    const auto waterGrainPixels = countChangedColorPixels(water, shiftedWater);
    const auto waveGrainPixels = countChangedColorPixels(wave, shiftedWave);
    const auto wavePixels = countChangedColorPixels(water, wave);
    const auto graniteGrainPixels = countChangedColorPixels(granite, shiftedGranite);
    const bool passed = waterGrainPixels == 0 && waveGrainPixels == 0 &&
        wavePixels > imageSide * imageSide / 8 && graniteGrainPixels > imageSide * imageSide / 8;
    std::printf(
        "[test-gpu] #321 surface material grain: %s | pixels changing by >2/255: flat water %zu, "
        "wavy water %zu, wave shape %zu, solid granite %zu\n",
        passed ? "PASS" : "FAIL", waterGrainPixels, waveGrainPixels, wavePixels, graniteGrainPixels
    );
    return passed;
}

} // namespace derivean::application::test

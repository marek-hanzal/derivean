#include "gpu/type/GpuSurfaceCellState.hpp"
#include "GpuContractTests.hpp"
#include "OrbitalFrameCapture.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuMaterialTable.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {

bool verifySurfaceMaterialFresnel(const render::device::GraphicsDevice& graphicsDevice) {
    namespace gpu = engine::gpu;
    namespace material = simulation::material;
    using material::MaterialIdentifier;

    auto world = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = 300.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    std::ranges::fill(world.initialPlanetState.bedrockElevationMeters, 0.0);
    std::ranges::fill(world.initialPlanetState.fluidDepthMeters, configuration.referenceFluidDepthMeters);
    world.currentPlanetState = world.initialPlanetState;
    // Keep atmospheric extinction out of the angular comparison.
    world.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;

    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    constexpr std::uint32_t imageSide = 129U;
    const OrbitalFrameCapture capture(graphicsDevice, imageSide, imageSide);
    if (!capture.isReady() || !simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[test-gpu] FAILED (surface Fresnel): offscreen setup\n");
        return false;
    }

    constexpr auto waterIndex = material::computeGpuMaterialTableIndex(MaterialIdentifier::Water);
    constexpr auto rockIndex = material::computeGpuMaterialTableIndex(MaterialIdentifier::Granite);
    auto materialTable = gpu::buildGpuMaterialParametersTable(configuration);
    if (std::abs(materialTable[waterIndex].refractiveIndexRelativeToAir - 1.333f) > 1.0e-5f ||
        materialTable[rockIndex].refractiveIndexRelativeToAir != 1.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (surface Fresnel): packed water and reference rock optics\n");
        return false;
    }
    // Zero diffuse albedo in the fixture table so that the captured surface measures direct specular.
    for (auto& entry : materialTable) {
        entry.linearAlbedoRed = 0.0f;
        entry.linearAlbedoGreen = 0.0f;
        entry.linearAlbedoBlue = 0.0f;
    }
    const auto tableBytes = static_cast<std::uint32_t>(materialTable.size() * sizeof(materialTable.front()));
    const SDL_GPUTransferBufferCreateInfo uploadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, tableBytes, 0U};
    auto* device = graphicsDevice.deviceHandle();
    const auto uploadOptics = [&]() {
        auto* transferBuffer = SDL_CreateGPUTransferBuffer(device, &uploadDescription);
        if (transferBuffer == nullptr) {
            return false;
        }
        const bool uploaded = render::simulation::uploadBufferBlocking(
            device, simulation.materialTableBuffer(), transferBuffer, materialTable.data(), tableBytes
        );
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return uploaded;
    };

    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    const auto installSurface = [&](MaterialIdentifier materialIdentifier) {
        constexpr float temperatureKelvin = 300.0f;
        const bool isWater = materialIdentifier == MaterialIdentifier::Water;
        const float materialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(materialIdentifier));
        const float enthalpy = static_cast<float>(
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, materialIdentifier)
        );
        for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            auto first = surface.begin() + domain * gpu::gpuSurfaceCellsPerDomain;
            gpu::GpuSurfaceCellState cell{};
            cell.bedrockElevationMeters = 0.0f;
            cell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
            cell.temperatureKelvin = temperatureKelvin;
            cell.depthTemperatureProduct = cell.fluidDepthMeters * enthalpy;
            cell.solidFraction = isWater ? 0.0f : 1.0f;
            cell.gpuMaterialIndex = materialIndex;
            cell.thermodynamicMaterialIndex = materialIndex;
            cell.thermalColumnDepthMeters = static_cast<float>(configuration.referenceFluidDepthMeters);
            std::fill_n(first, gpu::gpuSurfaceCellsPerDomain, cell);
        }
        return simulation.uploadSurfaceStatesBlocking(surface);
    };

    std::vector<std::uint8_t> image;
    world.cameraState.verticalFieldOfViewRadians = 0.12f;
    const auto measureSpecular = [&](float angleRadians, double& brightness) {
        const float horizontalDistance = 2.0f * std::tan(angleRadians);
        const glm::vec3 surfacePoint{0.0625f, 0.0f, -0.0625f};
        world.cameraState.surfacePositionMeters = surfacePoint + glm::vec3{0.0f, 2.0f, horizontalDistance};
        world.cameraState.surfacePitchRadians = angleRadians - std::numbers::pi_v<float> / 2.0f;
        world.cameraState.surfaceYawRadians = 0.0f;
        // Mirror the light and view across the flat surface normal to keep the half-vector vertical.
        const glm::vec3 sunDirection{0.0f, std::cos(angleRadians), -std::sin(angleRadians)};
        if (!capture.capture(renderer, simulation, world, sunDirection, 1.0f, image)) {
            return false;
        }
        unsigned int sum = 0U;
        for (std::uint32_t row = imageSide / 2U - 1U; row <= imageSide / 2U + 1U; ++row) {
            for (std::uint32_t column = imageSide / 2U - 1U; column <= imageSide / 2U + 1U; ++column) {
                const auto pixel = 4U * (row * imageSide + column);
                sum += image[pixel] + image[pixel + 1U] + image[pixel + 2U];
            }
        }
        brightness = static_cast<double>(sum) / 27.0;
        return true;
    };

    constexpr float grazingAngleRadians = 75.0f * std::numbers::pi_v<float> / 180.0f;
    double waterNormal = 0.0;
    double waterGrazing = 0.0;
    double rockNormal = 0.0;
    double rockGrazing = 0.0;
    if (!uploadOptics() || !installSurface(MaterialIdentifier::Water) ||
        !measureSpecular(0.0f, waterNormal) || !measureSpecular(grazingAngleRadians, waterGrazing) ||
        !installSurface(MaterialIdentifier::Granite) ||
        !measureSpecular(0.0f, rockNormal) || !measureSpecular(grazingAngleRadians, rockGrazing)) {
        std::fprintf(stderr, "[test-gpu] FAILED (surface Fresnel): material captures\n");
        return false;
    }

    // In the same water geometry, a 4% reflecting interface with 50.9% of the light must
    // match nominal 2.037% water at normal incidence, including after display tone mapping.
    materialTable[waterIndex].refractiveIndexRelativeToAir = 1.5f;
    configuration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter *= 0.02037 / 0.04;
    double equivalentWaterNormal = 0.0;
    if (!uploadOptics() || !installSurface(MaterialIdentifier::Water) ||
        !measureSpecular(0.0f, equivalentWaterNormal)) {
        std::fprintf(stderr, "[test-gpu] FAILED (surface Fresnel): irradiance control capture\n");
        return false;
    }
    // Two 8-bit codes allow for quantization and backend variation. Larger margins keep the
    // material and angular contrasts distinct even after tone mapping.
    const bool verified = std::abs(waterNormal - equivalentWaterNormal) <= 2.0 &&
        rockNormal > waterNormal + 8.0 && waterGrazing > waterNormal + 8.0 && rockGrazing > rockNormal + 4.0;
    std::printf(
        "[test-gpu] %s (surface Fresnel) mean display code: water normal=%.2f grazing=%.2f irradianceControl=%.2f "
        "rock normal=%.2f grazing=%.2f\n",
        verified ? "PASS" : "FAILED", waterNormal, waterGrazing, equivalentWaterNormal, rockNormal, rockGrazing
    );
    return verified;
}

} // namespace derivean::application::test

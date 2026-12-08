// Submerged rendering checks share the same controlled GPU surface, offscreen render and depth readback (361 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "GpuContractTests.hpp"
#include "NeutralDisplayRadiance.hpp"
#include "VacuumSkyCapture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

namespace material = simulation::material;
constexpr std::uint32_t imageSide = 512U;
constexpr std::uint32_t imageBytes = imageSide * imageSide * 4U;
constexpr std::uint32_t centerPixel = (imageSide / 2U) * (imageSide + 1U);

struct LightSample {
    std::array<int, 3> color{};
    float depth = 0.0f;
    double solarRadianceSum = 0.0;
    glm::dvec2 solarCentroidPixels{0.0};
    double captureMilliseconds = 0.0;
    int peakRed = 0;
    int measurableSolarPixels = 0;
};

void measureSolarDisc(LightSample& sample, const std::uint8_t* bytes, bool blueFirst) {
    const auto redAt = [&](int eastPixel, int downPixel) {
        constexpr int centerCoordinate = static_cast<int>(imageSide / 2U);
        const auto pixel = static_cast<std::size_t>(centerCoordinate + downPixel) * imageSide +
            static_cast<std::size_t>(centerCoordinate + eastPixel);
        return bytes[4U * pixel + (blueFirst ? 2U : 0U)];
    };
    const double background = neutralAgxRadianceByByte[redAt(-5, -5)];
    for (int downPixel = -5; downPixel < 5; ++downPixel) {
        for (int eastPixel = -5; eastPixel < 5; ++eastPixel) {
            const int red = redAt(eastPixel, downPixel);
            const double radiance = std::max(0.0, neutralAgxRadianceByByte[red] - background);
            sample.peakRed = std::max(sample.peakRed, red);
            sample.measurableSolarPixels += red >= 70;
            sample.solarRadianceSum += radiance;
            sample.solarCentroidPixels += radiance * glm::dvec2{eastPixel + 0.5, downPixel + 0.5};
        }
    }
    if (sample.solarRadianceSum > 0.0) sample.solarCentroidPixels /= sample.solarRadianceSum;
}

int brightestChannel(const LightSample& sample) {
    return std::ranges::max(sample.color);
}

int greatestColorDifference(const LightSample& first, const LightSample& second) {
    return std::max({
        std::abs(first.color[0] - second.color[0]),
        std::abs(first.color[1] - second.color[1]),
        std::abs(first.color[2] - second.color[2]),
    });
}

} // namespace

bool verifySubmergedLight(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = 300.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    auto& initialPlanet = worldState.initialPlanetState;
    initialPlanet = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    std::ranges::fill(initialPlanet.bedrockElevationMeters, 0.0);
    std::ranges::fill(initialPlanet.fluidDepthMeters, configuration.referenceFluidDepthMeters);
    worldState.currentPlanetState = initialPlanet;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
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
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, 2U * imageBytes, 0U};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !depth || !transfer) {
        return false;
    }

    const bool blueFirst = colorInformation.format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ||
        colorInformation.format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM_SRGB;
    glm::vec3 sunDirection = glm::normalize(glm::vec3{-0.5f, 0.83f, -0.29f});
    const glm::vec3 up{0.0f, 1.0f, 0.0f};
    const glm::vec3 grazing = glm::normalize(glm::vec3{0.93f, 0.35f, 0.1f});
    const glm::vec3 screenUp{0.0f, 0.0f, 1.0f};
    const auto capture = [&](float cameraHeightMeters, glm::vec3 direction, LightSample& sample, float eastMeters = 0.0f,
                             float fieldOfViewRadians = 0.53f, bool measureDisc = false) {
        const auto projection = camera::computeReversedZProjectionMatrix(fieldOfViewRadians, 1.0f, 0.08f, 2.0e7f);
        const glm::vec3 eye{eastMeters, cameraHeightMeters, 0.0f};
        worldState.cameraState.surfacePositionMeters = eye;
        const auto matrix = projection * glm::lookAtRH(eye, eye + direction, screenUp);
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        renderer.drawWorld(
            commands, color.get(), depth.get(), {imageSide, imageSide}, simulationEngine, worldState,
            matrix, eye, sunDirection
        );
        auto* copyPass = SDL_BeginGPUCopyPass(commands);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        SDL_GPUTextureRegion source{};
        source.texture = color.get();
        source.w = source.h = imageSide;
        source.d = 1U;
        SDL_GPUTextureTransferInfo destination{transfer.get(), 0U, imageSide, imageSide};
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        source.texture = depth.get();
        destination.offset = imageBytes;
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        const auto submissionTime = std::chrono::steady_clock::now();
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        renderer.resolveHorizonSubmission(commands, fence != nullptr);
        if (fence == nullptr) {
            return false;
        }
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        sample.captureMilliseconds = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - submissionTime
        ).count();
        SDL_ReleaseGPUFence(device, fence);
        if (!finished) {
            return false;
        }
        const auto* bytes = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
        if (bytes == nullptr) {
            return false;
        }
        const auto* center = bytes + centerPixel * 4U;
        sample.color = {center[blueFirst ? 2 : 0], center[1], center[blueFirst ? 0 : 2]};
        std::memcpy(&sample.depth, center + imageBytes, sizeof(sample.depth));
        if (measureDisc) measureSolarDisc(sample, bytes, blueFirst);
        SDL_UnmapGPUTransferBuffer(device, transfer.get());
        return true;
    };

    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    const auto uploadFluid = [&](material::MaterialIdentifier identifier, float temperatureKelvin, float eastSlope = 0.0f) {
        const float materialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(identifier));
        const float specificEnthalpy = static_cast<float>(material::computeSpecificEnthalpyEquivalentKelvin(
            temperatureKelvin, identifier
        ));
        for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            gpu::GpuSurfaceCellState cell{};
            cell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
            cell.temperatureKelvin = temperatureKelvin;
            cell.depthTemperatureProduct = cell.fluidDepthMeters * specificEnthalpy;
            cell.gpuMaterialIndex = cell.thermodynamicMaterialIndex = materialIndex;
            cell.thermalColumnDepthMeters = static_cast<float>(configuration.referenceFluidDepthMeters);
            const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domain];
            for (std::size_t column = 0; column < gpu::gpuSurfaceCellsPerDomain; ++column) {
                const float eastMeters =
                    (static_cast<float>(column % gpu::gpuSurfaceDomainDimension) + 0.5f -
                        0.5f * gpu::gpuSurfaceDomainDimension) * spacingMeters;
                cell.bedrockElevationMeters = eastSlope * std::clamp(eastMeters, -2.0f, 2.0f);
                surface[domain * gpu::gpuSurfaceCellsPerDomain + column] = cell;
            }
        }
        return simulationEngine.uploadSurfaceStatesBlocking(surface);
    };

    LightSample darkAbove;
    LightSample darkBulk;
    LightSample darkReflection;
    LightSample darkNearSurface;
    if (!uploadFluid(material::MaterialIdentifier::Water, 300.0f) ||
        !capture(2.0f, -up, darkAbove) || !capture(-2.0f, -up, darkBulk) ||
        !capture(-2.0f, grazing, darkReflection) || !capture(-0.02f, up, darkNearSurface)) {
        return false;
    }
    const bool darkWater = brightestChannel(darkAbove) == 0 && brightestChannel(darkBulk) == 0 &&
        brightestChannel(darkReflection) == 0 && brightestChannel(darkNearSurface) == 0 &&
        darkAbove.depth > 0.0f && darkBulk.depth == 0.0f && darkReflection.depth > 0.0f && darkNearSurface.depth > 0.0f;
    std::printf(
        "[test-gpu] #285 dark water peak channels above/bulk/reflection/near-surface: %d/%d/%d/%d | depths %.4f/%.4f/%.4f/%.4f %s\n",
        brightestChannel(darkAbove), brightestChannel(darkBulk), brightestChannel(darkReflection), brightestChannel(darkNearSurface),
        darkAbove.depth, darkBulk.depth, darkReflection.depth, darkNearSurface.depth, darkWater ? "(PASS)" : "(FAIL)"
    );

    configuration.astronomyConfiguration.enableSolarInsolation = true;
    LightSample litBulk;
    LightSample litReflection;
    if (!capture(-2.0f, -up, litBulk) || !capture(-2.0f, grazing, litReflection)) {
        return false;
    }
    const bool litWater = brightestChannel(litBulk) > 4 && brightestChannel(litReflection) > 4;
    std::printf("[test-gpu] #285 lit water peak channels bulk/reflection: %d/%d %s\n",
        brightestChannel(litBulk), brightestChannel(litReflection), litWater ? "(PASS)" : "(FAIL)");

    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;
    LightSample insideNearPlane;
    LightSample outsideNearPlane;
    if (!capture(-0.079f, up, insideNearPlane) || !capture(-0.081f, up, outsideNearPlane)) {
        return false;
    }
    const int transitionDifference = greatestColorDifference(insideNearPlane, outsideNearPlane);
    const bool continuousTransition = insideNearPlane.depth > 0.0f && outsideNearPlane.depth > 0.0f &&
        brightestChannel(insideNearPlane) > 4 && transitionDifference <= 3;
    std::printf("[test-gpu] #285 near plane change: maximum RGB delta %d, depths %.4f/%.4f %s\n",
        transitionDifference, insideNearPlane.depth, outsideNearPlane.depth, continuousTransition ? "(PASS)" : "(FAIL)");

    // At 45 degrees this east-rising plane reaches the near plane at a vertical camera depth of 0.04525 m.
    // Its outward normal puts the ray beyond the critical angle, while a horizontal reference plane does not.
    LightSample nearSlope;
    LightSample farSlope;
    const glm::vec3 slopeView = glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f});
    constexpr float eastSlope = 0.2f;
    constexpr float slopeEyeEastMeters = 0.094f;
    constexpr float slopeSurfaceMeters = eastSlope * slopeEyeEastMeters;
    // The shallow sample intersects the surface inside the standard 8 cm near plane.
    if (!uploadFluid(material::MaterialIdentifier::Water, 300.0f, eastSlope) ||
        !capture(slopeSurfaceMeters - 0.020f, slopeView, nearSlope, slopeEyeEastMeters) ||
        !capture(slopeSurfaceMeters - 0.046f, slopeView, farSlope, slopeEyeEastMeters)) {
        return false;
    }
    const int slopeDifference = greatestColorDifference(nearSlope, farSlope);
    const bool continuousSlope = nearSlope.depth > 0.0f && farSlope.depth > 0.0f &&
        brightestChannel(nearSlope) > 4 && slopeDifference <= 3;
    std::printf("[test-gpu] #285 sloped near plane change: maximum RGB delta %d, depths %.4f/%.4f %s\n",
        slopeDifference, nearSlope.depth, farSlope.depth, continuousSlope ? "(PASS)" : "(FAIL)");

    configuration.astronomyConfiguration.enableSolarInsolation = false;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 0.0;
    LightSample magmaBulk;
    LightSample magmaUnderside;
    if (!uploadFluid(material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite), 2250.0f) ||
        !capture(-2.0f, -up, magmaBulk) || !capture(-0.15f, up, magmaUnderside)) {
        return false;
    }
    const auto glowsWithoutLight = [](const LightSample& sample) {
        return sample.color[0] > 16 && sample.color[0] > sample.color[2];
    };
    const bool hotFluid = glowsWithoutLight(magmaBulk) && glowsWithoutLight(magmaUnderside) && magmaUnderside.depth > 0.0f;
    std::printf("[test-gpu] #285 unlit magma bulk/underside red: %d/%d %s\n",
        magmaBulk.color[0], magmaUnderside.color[0], hotFluid ? "(PASS)" : "(FAIL)");
    // Keep the solar signal below display clipping so the inverse curve measures relative linear radiance.
    configuration.astronomyConfiguration.enableSolarInsolation = true;
    configuration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = 38.0;
    if (!uploadFluid(material::MaterialIdentifier::Water, 300.0f)) return false;
    constexpr float solarFieldOfViewRadians = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const render::world::CameraSubmergenceState clippedCamera{
        {0.02f, static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water)), 300.0f, 0.0f},
        {0.0f, 1.0f, 0.0f, 0.0f}
    };
    // The local sheet is depth-clamped before the near plane. Draw the production sky pass alone
    // to exercise pixels where no local water fragment is emitted.
    VacuumSkyCapture skyCapture{graphicsDevice, solarFieldOfViewRadians};
    if (!skyCapture.initialize(imageSide, clippedCamera, simulationEngine.materialTableBuffer())) return false;
    const auto skyProjection = camera::computeReversedZProjectionMatrix(solarFieldOfViewRadians, 1.0f, 0.08f, 2.0e7f);
    std::vector<std::uint8_t> skyImage;
    const float rayStep = 2.0f * std::tan(0.5f * solarFieldOfViewRadians) / imageSide;
    constexpr std::array phases{glm::vec2{0.0f, 0.0f}, glm::vec2{0.25f, 0.0f},
        glm::vec2{0.0f, 0.5f}, glm::vec2{0.5f, 0.5f}};
    bool solarDiscPassed = true;
    for (const float airZenithRadians : {0.0f, std::numbers::pi_v<float> / 6.0f}) {
        sunDirection = {std::sin(airZenithRadians), std::cos(airZenithRadians), 0.0f};
        const float waterZenithRadians = std::asin(std::sin(airZenithRadians) / 1.333f);
        const glm::vec3 solarRay{std::sin(waterZenithRadians), std::cos(waterZenithRadians), 0.0f};
        const auto screenRight = glm::normalize(glm::cross(solarRay, screenUp));
        for (const bool skyPass : {true, false}) {
            const float depthMeters = skyPass ? clippedCamera.depthMaterialAndTemperature.x : 0.20f;
            double smallestRadiance = std::numeric_limits<double>::infinity();
            double largestRadiance = 0.0;
            glm::dvec2 firstCentroidPixels{0.0};
            bool footprintPassed = true;
            for (const auto phase : phases) {
                const glm::vec3 aim = glm::normalize(solarRay + rayStep * (phase.x * screenRight - phase.y * screenUp));
                LightSample sample;
                if (skyPass) {
                    render::world::SkyDomeUniforms uniforms{};
                    uniforms.cameraRelativeInverseViewProjection =
                        glm::inverse(skyProjection * glm::lookAtRH(glm::vec3{0.0f}, aim, screenUp));
                    uniforms.sunDirectionAndSolarScale = {sunDirection, 0.028f};
                    uniforms.sunDirectIrradiance = {0.1f, 0.1f, 0.1f, 0.0f};
                    uniforms.submergedSunDirection = {sunDirection, 0.0f};
                    if (!skyCapture.render(uniforms, &skyImage, sample.captureMilliseconds)) return false;
                    measureSolarDisc(sample, skyImage.data(), false);
                } else if (!capture(-depthMeters, aim, sample, 0.0f, solarFieldOfViewRadians, true)) {
                    return false;
                }
                smallestRadiance = std::min(smallestRadiance, sample.solarRadianceSum);
                largestRadiance = std::max(largestRadiance, sample.solarRadianceSum);
                const glm::dvec2 centroidPixels = sample.solarCentroidPixels + glm::dvec2{phase};
                if (phase.x == 0.0f && phase.y == 0.0f) firstCentroidPixels = centroidPixels;
                const double centerError = glm::length(centroidPixels);
                const double centroidDrift = glm::length(centroidPixels - firstCentroidPixels);
                footprintPassed &= (skyPass || sample.depth > 0.0f) &&
                    sample.peakRed >= 95 && sample.peakRed < 245 &&
                    centerError <= 0.15 && centroidDrift <= 0.10;
                std::printf(
                    "[test-338] %s water zenith %.3f degrees depth=%.2f m phase=(%.2f,%.2f) radiance=%.5f "
                    "peak=%d pixels=%d center error=%.3f px drift=%.3f px submit-to-fence=%.3f ms\n",
                    skyPass ? "sky" : "underside", waterZenithRadians * 180.0f / std::numbers::pi_v<float>,
                    depthMeters, phase.x, phase.y,
                    sample.solarRadianceSum, sample.peakRed, sample.measurableSolarPixels, centerError, centroidDrift,
                    sample.captureMilliseconds
                );
            }
            const double ratio = largestRadiance > 0.0 ? smallestRadiance / largestRadiance : 0.0;
            const bool passed = footprintPassed && ratio >= 0.96;
            std::printf("[test-338] integrated disc stability: min/max=%.5f (%s)\n", ratio, passed ? "PASS" : "FAIL");
            solarDiscPassed &= passed;
        }
    }
    return darkWater && litWater && continuousTransition && continuousSlope && hotFluid && solarDiscPassed;
}

} // namespace derivean::application::test

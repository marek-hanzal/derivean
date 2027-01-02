// Cohesive headless Metal GPU contract verification suite (682 lines) for the chained volumetric cloud & optics
// architecture: #811 (HG + Draine analytical Mie phase quadrature, forward silver lining, 90-deg trough, 180-deg
// glory), #807 (64x64 Terrain-to-Cloud Bounce Radiance Map Ice Blink vs dark ocean Water Sky, golden desert tint,
// nocturnal glowing volcanic plume underglow, and 32 KiB VRAM budget), #805 (2-channel Beer Volumetric Shadow Maps
// overcast direct-sun extinction with Eddington diffuse sky, VolumetricPlume shadow casting under both clear and
// cloudy skies, and <= 540 KiB VRAM), and #624 (multi-layer clouds, interactive 3D cloud advection impulses, 4x4 Bayer
// temporal convergence & 1440p GPU speedup, frame-0 cancellation rollback safety, <= 32 MiB VRAM budget, and zero
// vacuum memory overhead).
#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "volumetric-clouds/schema/VolumetricCloudImpulse.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/EvaluateMieScatteringPhase.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double volumetricCloudTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] simulation::columnAtmosphere::PlanetAtmosphereState buildModernCloudAtmosphereState() noexcept {
    using namespace simulation::columnAtmosphere;
    const double surfaceArea = earthReferenceSurfaceAreaSquareMeters;
    const double surfaceGravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (surfaceArea / surfaceGravity);
    PlanetAtmosphereState state{};
    state.atmosphericNitrogenMassKilograms = 1.00 * massPerBar;
    state.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    state.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    state.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(state, surfaceGravity, surfaceArea, 288.0, 0.10);
    return state;
}

[[nodiscard]] render::world::SpaceSkyLayout buildVolumetricCloudTestSkyLayout(const glm::dvec3& sunDirectionUnit,
                                                                              bool nightMode = false) {
    using namespace simulation::astronomy;
    auto orbitConfiguration = makeInitialOrbitConfiguration();
    orbitConfiguration.initialSpinPhaseRadians = 0.0;
    const double modernTimeSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
    auto skyAstronomy = evaluatePlanetSkyAstronomy(orbitConfiguration, {modernTimeSeconds, 0.0});
    const glm::dvec3 normalizedSun = glm::normalize(sunDirectionUnit);
    const double sunDistanceMeters = glm::length(glm::dvec3{skyAstronomy.earthCenteredSunPositionMeters.coordinateX,
                                                            skyAstronomy.earthCenteredSunPositionMeters.coordinateY,
                                                            skyAstronomy.earthCenteredSunPositionMeters.coordinateZ});
    skyAstronomy.earthCenteredSunPositionMeters = {
        normalizedSun.x * sunDistanceMeters,
        normalizedSun.y * sunDistanceMeters,
        normalizedSun.z * sunDistanceMeters,
    };
    skyAstronomy.moon.earthCenteredPositionMeters = {
        -normalizedSun.x * 384'400'000.0,
        -normalizedSun.y * 384'400'000.0,
        -normalizedSun.z * 384'400'000.0,
    };
    auto layout = render::world::buildPlanetSpaceSkyLayout(
        skyAstronomy, observeMoon(skyAstronomy, {}),
        observeSolarEclipse(skyAstronomy, {}, volumetricCloudTestPlanetRadiusMeters),
        evaluateLunarEclipse(skyAstronomy, volumetricCloudTestPlanetRadiusMeters),
        volumetricCloudTestPlanetRadiusMeters);
    if (nightMode) {
        layout.moonDirectionAndAngularRadius = {0.0f, 0.0f, 0.0f, 0.0f};
        layout.moonSunwardDirectionAndIrradianceScale = {0.0f, 0.0f, 0.0f, 0.0f};
    }
    return layout;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildUniformAlbedoPlanetaryRelief(
    glm::vec3 matteAlbedoRgb, std::uint64_t identityNumber, float surfaceTemperatureKelvin = 285.0f) {
    auto planetaryRelief = std::make_shared<engine::surfaceExplorer::PlanetarySurfaceRelief>();
    planetaryRelief->grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        1U, volumetricCloudTestPlanetRadiusMeters);
    planetaryRelief->referenceRadiusMeters = volumetricCloudTestPlanetRadiusMeters;
    const std::size_t cellCount = planetaryRelief->grid->totalCellCount;
    planetaryRelief->cellElevationsMeters.assign(cellCount, 0.0);
    planetaryRelief->cellColumns.assign(cellCount, engine::surfaceExplorer::makeSurfaceVoxelColumn(0.0));
    planetaryRelief->cellSurfaceTemperaturesKelvin.assign(cellCount, surfaceTemperatureKelvin);
    planetaryRelief->cellMatteAlbedoRgb.assign(cellCount, matteAlbedoRgb);
    planetaryRelief->isUniformElevation = true;
    planetaryRelief->isUniformTemperature = true;
    engine::surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*planetaryRelief);

    engine::surfaceExplorer::SurfaceRelief relief{};
    relief.reference = engine::surfaceExplorer::makeSurfaceVoxelColumn(0.0);
    relief.planetaryCells = std::move(planetaryRelief);
    relief.sourceRunIdentity = identityNumber;
    relief.sourceMatterRevision = identityNumber * 100U + 1U;
    relief.baseRevision = identityNumber * 100U + 1U;
    relief.revision = identityNumber * 100U + 1U;
    return relief;
}

[[nodiscard]] PresentedFrame::Surface renderVolumetricCloudProbeFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief* relief, const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics, bool enableTemporalCloudReprojection,
    std::uint32_t widthPixels = 320U, std::uint32_t heightPixels = 200U,
    std::span<const engine::seismicMechanics::VolumetricPlumeInstance> volumetricPlumes = {},
    std::span<const render::volumetricClouds::VolumetricCloudImpulse> volumetricCloudImpulses = {},
    double displayTimeSeconds = 0.0) {
    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.blueNoiseDitherFrameIndexOverride = 0U;
    options.liveSurfaceElapsedSeconds = displayTimeSeconds;
    options.surfaceAtmosphericPressureScale = static_cast<float>(
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = atmosphericOptics;
    options.enableTemporalCloudReprojection = enableTemporalCloudReprojection;
    options.volumetricPlumes = volumetricPlumes;
    options.volumetricCloudImpulses = volumetricCloudImpulses;

    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       volumetricCloudTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                       relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] double computeMeanAbsoluteRgbDifference(const SDL_Surface& firstSurface, const SDL_Surface& secondSurface,
                                                      int startX, int startY, int patchWidth,
                                                      int patchHeight) noexcept {
    if (firstSurface.w != secondSurface.w || firstSurface.h != secondSurface.h || patchWidth <= 0 || patchHeight <= 0) {
        return 255.0;
    }
    double absoluteDifferenceSum = 0.0;
    std::size_t channelSampleCount = 0U;
    for (int row = startY; row < startY + patchHeight; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(firstSurface.pixels) + row * firstSurface.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(secondSurface.pixels) + row * secondSurface.pitch;
        for (int column = startX; column < startX + patchWidth; ++column) {
            const int offset = column * 3;
            absoluteDifferenceSum +=
                std::abs(static_cast<double>(firstRow[offset]) - static_cast<double>(secondRow[offset])) +
                std::abs(static_cast<double>(firstRow[offset + 1]) - static_cast<double>(secondRow[offset + 1])) +
                std::abs(static_cast<double>(firstRow[offset + 2]) - static_cast<double>(secondRow[offset + 2]));
            channelSampleCount += 3U;
        }
    }
    return channelSampleCount > 0U ? (absoluteDifferenceSum / static_cast<double>(channelSampleCount)) : 255.0;
}

[[nodiscard]] double integratePhaseFunctionSphericalNormalization(auto&& phaseEvaluator) noexcept {
    constexpr int intervalCount = 4000;
    double uniformIntervalSum = 0.0;
    const double uniformStep = 1.9 / static_cast<double>(intervalCount);
    for (int sampleIndex = 0; sampleIndex < intervalCount; ++sampleIndex) {
        const double cosineAngle = -1.0 + (static_cast<double>(sampleIndex) + 0.5) * uniformStep;
        uniformIntervalSum += phaseEvaluator(cosineAngle) * uniformStep;
    }
    double forwardPeakSum = 0.0;
    const double transformedStep = std::pow(0.1, 0.25) / static_cast<double>(intervalCount);
    for (int sampleIndex = 0; sampleIndex < intervalCount; ++sampleIndex) {
        const double transformedVariable = (static_cast<double>(sampleIndex) + 0.5) * transformedStep;
        const double cosineAngle = 1.0 - std::pow(transformedVariable, 4.0);
        const double jacobian = 4.0 * transformedVariable * transformedVariable * transformedVariable;
        forwardPeakSum += phaseEvaluator(cosineAngle) * jacobian * transformedStep;
    }
    return (uniformIntervalSum + forwardPeakSum) * 2.0 * std::numbers::pi;
}

[[nodiscard]] double measureCloudyFrameGpuMilliseconds(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics, bool enableTemporalCloudReprojection) {
    constexpr std::uint32_t benchmarkWidthPixels = 1440U;
    constexpr std::uint32_t benchmarkHeightPixels = 900U;
    constexpr int warmupFrameCount = 8;
    constexpr int measuredFrameCount = 24;
    SDL_GPUDevice* deviceHandle = graphicsDevice.deviceHandle();
    PresentedFrame benchmarkFrame;
    SDL_GPUTexture* renderTarget = benchmarkFrame.prepare(deviceHandle, graphicsDevice.swapchainFormat(),
                                                          benchmarkWidthPixels, benchmarkHeightPixels);
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(benchmarkWidthPixels, benchmarkHeightPixels);
    if (renderTarget == nullptr || depthTarget == nullptr) {
        return std::numeric_limits<double>::infinity();
    }

    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = static_cast<float>(
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = atmosphericOptics;
    options.enableTemporalCloudReprojection = enableTemporalCloudReprojection;
    const float aspectRatio = static_cast<float>(benchmarkWidthPixels) / static_cast<float>(benchmarkHeightPixels);

    const auto runSingleFrameSequence = [&](int frameCount, double& elapsedMillisecondsOut) -> bool {
        const auto started = std::chrono::steady_clock::now();
        for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
            options.liveSurfaceElapsedSeconds = static_cast<double>(frameIndex) * 0.016;
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
            if (commandBuffer == nullptr) {
                return false;
            }
            const bool drawn =
                renderer.draw(commandBuffer, renderTarget, depthTarget, skyTextures, explorer,
                              volumetricCloudTestPlanetRadiusMeters, aspectRatio, skyLayout, nullptr, options);
            SDL_GPUFence* fence = drawn ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            if (!drawn) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
            }
            renderer.finishSubmission(fence != nullptr);
            if (fence == nullptr) {
                return false;
            }
            const bool waited = SDL_WaitForGPUFences(deviceHandle, true, &fence, 1U);
            SDL_ReleaseGPUFence(deviceHandle, fence);
            if (!waited) {
                return false;
            }
        }
        elapsedMillisecondsOut =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        return true;
    };

    renderer.resetVolumetricCloudTemporalState();
    double warmupMilliseconds = 0.0;
    if (!runSingleFrameSequence(warmupFrameCount, warmupMilliseconds)) {
        return std::numeric_limits<double>::infinity();
    }
    double measuredMilliseconds = 0.0;
    if (!runSingleFrameSequence(measuredFrameCount, measuredMilliseconds)) {
        return std::numeric_limits<double>::infinity();
    }
    return measuredMilliseconds / static_cast<double>(measuredFrameCount);
}

} // namespace

bool verifyVolumetricCloudsGpu(render::device::GraphicsDevice&) {
    // 1. #811 Analytical HG + Draine Mie Phase quadrature & angular signature checks (CPU double precision).
    bool miePhaseAnalyticalPassed = true;
    double worstExactNormalizationError = 0.0;
    double worstRegularizedNormalizationError = 0.0;
    double minimumGloryToSideRatio = 100.0;
    for (const double dropletDiameterMicrometers : std::array<double, 4U>{5.0, 10.0, 20.0, 50.0}) {
        const double exactIntegral = integratePhaseFunctionSphericalNormalization([&](double cosineAngle) noexcept {
            return render::world::evaluateJendersieDeonMiePhase(cosineAngle, dropletDiameterMicrometers);
        });
        const double regularizedIntegral =
            integratePhaseFunctionSphericalNormalization([&](double cosineAngle) noexcept {
                return render::world::evaluateRegularizedJendersieDeonMiePhase(cosineAngle, dropletDiameterMicrometers,
                                                                               0.80);
            });
        worstExactNormalizationError = std::max(worstExactNormalizationError, std::abs(exactIntegral - 1.0));
        worstRegularizedNormalizationError =
            std::max(worstRegularizedNormalizationError, std::abs(regularizedIntegral - 1.0));

        const double forwardPeak =
            render::world::evaluateRegularizedJendersieDeonMiePhase(1.0, dropletDiameterMicrometers, 0.80);
        const double sideTrough =
            render::world::evaluateRegularizedJendersieDeonMiePhase(0.0, dropletDiameterMicrometers, 0.80);
        const double backscatterGlory =
            render::world::evaluateRegularizedJendersieDeonMiePhase(-1.0, dropletDiameterMicrometers, 0.80);
        const double gloryToSideRatio = backscatterGlory / std::max(sideTrough, 1.0e-12);
        minimumGloryToSideRatio = std::min(minimumGloryToSideRatio, gloryToSideRatio);
        miePhaseAnalyticalPassed &= (forwardPeak > sideTrough * 50.0) && (gloryToSideRatio > 1.25);
    }
    miePhaseAnalyticalPassed &=
        (worstExactNormalizationError < 1.0e-4) && (worstRegularizedNormalizationError < 1.0e-4);

    render::device::GraphicsDevice headlessDevice;
    if (!headlessDevice.initialize(nullptr)) {
        std::fprintf(stderr, "[volumetric-clouds] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        render::world::PlanetSurfaceRenderer surfaceRenderer;
        render::world::SpaceSkyTextures skyTextures;
        if (surfaceRenderer.initialize(headlessDevice) && skyTextures.initialize(headlessDevice)) {
            const auto modernAtmosphere = buildModernCloudAtmosphereState();
            const auto modernOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                modernAtmosphere, simulation::columnAtmosphere::earthReferenceSurfaceGravityMetersPerSecondSquared,
                288.0);
            auto clearOptics = modernOptics;
            clearOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
            clearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

            auto brokenCloudOptics = modernOptics;
            brokenCloudOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.68f;
            brokenCloudOptics.cloudDeckAltitudeCoverageAndExtinction.w = 0.0085f;

            auto overcastOptics = modernOptics;
            overcastOptics.cloudDeckAltitudeCoverageAndExtinction.z = 1.0f;
            overcastOptics.cloudDeckAltitudeCoverageAndExtinction.w = 0.022f;

            const auto daySunLayout =
                buildVolumetricCloudTestSkyLayout(glm::normalize(glm::dvec3{0.55, 0.72, -0.42}), false);
            const auto nightLayout = buildVolumetricCloudTestSkyLayout(glm::dvec3{0.0, -1.0, 0.0}, true);

            // 2. #624 Vacuum zero-VRAM check before activating cloudy atmosphere.
            const auto vacuumState = simulation::columnAtmosphere::PlanetAtmosphereState{};
            const auto vacuumOptics = render::world::AtmosphericOpticalUniforms{};
            const auto skyExplorer = makeTestSurfaceExplorer(true, 18.0, 0.35, 0.32, {180'000.0, 180'000.0});
            const auto vacuumFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, skyExplorer, nullptr,
                                                daySunLayout, vacuumState, vacuumOptics, false);
            const auto vacuumMemory = surfaceRenderer.allocatedGpuBytesBreakdown();
            const std::size_t vacuumNewCloudSystemBytes = vacuumMemory.volumetricCloudAdvectionBytes +
                                                          vacuumMemory.terrainBounceRadianceMapBytes +
                                                          vacuumMemory.volumetricBeerShadowMapBytes;

            // 2b. Verify frame-0 command-buffer cancellation rollback safety across all new volumetric cloud, bounce,
            //     Beer shadow, sky, and plume fallback-upload services before the first committed cloudy frame.
            bool cancelRollbackPassed = false;
            {
                PresentedFrame cancelFrame;
                SDL_GPUTexture* cancelColor =
                    cancelFrame.prepare(headlessDevice.deviceHandle(), headlessDevice.swapchainFormat(), 320U, 200U);
                SDL_GPUTexture* cancelDepth = headlessDevice.prepareDepthTarget(320U, 200U);
                if (cancelColor != nullptr && cancelDepth != nullptr) {
                    render::world::PlanetSurfaceDrawOptions cancelOptions{};
                    cancelOptions.exposureAdaptationDeltaSeconds = 0.0f;
                    cancelOptions.surfaceAtmosphericPressureScale =
                        static_cast<float>(modernAtmosphere.surfacePressurePascals /
                                           simulation::columnAtmosphere::standardAtmospherePascals);
                    cancelOptions.atmosphericScaleHeightMeters = static_cast<float>(modernAtmosphere.scaleHeightMeters);
                    cancelOptions.atmosphericOptics = brokenCloudOptics;
                    cancelOptions.enableTemporalCloudReprojection = true;
                    cancelOptions.asyncComputeOverlapEnabled = false;
                    SDL_GPUCommandBuffer* cancelledCommands =
                        SDL_AcquireGPUCommandBuffer(headlessDevice.deviceHandle());
                    if (cancelledCommands != nullptr) {
                        const bool recorded =
                            surfaceRenderer.draw(cancelledCommands, cancelColor, cancelDepth, skyTextures, skyExplorer,
                                                 volumetricCloudTestPlanetRadiusMeters, 320.0f / 200.0f, daySunLayout,
                                                 nullptr, cancelOptions);
                        SDL_CancelGPUCommandBuffer(cancelledCommands);
                        surfaceRenderer.finishSubmission(false);
                        cancelRollbackPassed =
                            recorded && !surfaceRenderer.planetSurfaceSkyRenderer().lastFrameUsedTemporalReprojection();
                    }
                }
            }

            // 3. #807 Terrain-to-Cloud Bounce Radiance Map: Snow Ice Blink vs Dark Ocean Water Sky vs Golden Desert vs
            //    Nocturnal Glowing Volcanic/Lava Plume.
            const auto snowRelief = buildUniformAlbedoPlanetaryRelief({0.88f, 0.90f, 0.94f}, 8071U);
            const auto oceanRelief = buildUniformAlbedoPlanetaryRelief({0.04f, 0.05f, 0.07f}, 8072U);
            const auto desertRelief = buildUniformAlbedoPlanetaryRelief({0.84f, 0.56f, 0.24f}, 8073U);
            const auto undersideExplorer = makeTestSurfaceExplorer(true, 24.0, 0.40, 0.42, {180'000.0, 180'000.0});

            // Warm each relief clipmap once before sampling so SurfaceLightingClipmap bakes the new albedo cleanly.
            const auto snowWarmup =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &snowRelief, daySunLayout, modernAtmosphere, overcastOptics, false);
            const auto snowCloudFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &snowRelief, daySunLayout, modernAtmosphere, overcastOptics, false);

            const auto oceanWarmup =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &oceanRelief, daySunLayout, modernAtmosphere, overcastOptics, false);
            const auto oceanCloudFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &oceanRelief, daySunLayout, modernAtmosphere, overcastOptics, false);

            const auto desertWarmup =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &desertRelief, daySunLayout, modernAtmosphere, overcastOptics, false);
            const auto desertCloudFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &desertRelief, daySunLayout, modernAtmosphere, overcastOptics, false);

            const auto nightNoPlumeFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, undersideExplorer,
                                                &oceanRelief, nightLayout, modernAtmosphere, overcastOptics, false);

            const auto undersideView = engine::surfaceExplorer::readSurfaceExplorerView(
                undersideExplorer, volumetricCloudTestPlanetRadiusMeters, &oceanRelief);
            const glm::dvec3 lavaPlumeChartPoint = undersideView.eyeMeters +
                                                   glm::dvec3{0.0, volumetricCloudTestPlanetRadiusMeters, 0.0} +
                                                   glm::dvec3{undersideView.look.x, 0.0, undersideView.look.z} * 1200.0;
            const glm::dvec3 lavaPlumeWorldCenter =
                engine::surfaceExplorer::surfaceDirectionToWorld(undersideExplorer, lavaPlumeChartPoint);
            const engine::seismicMechanics::VolumetricPlumeInstance glowingLavaPlume{
                .worldCenterMeters = lavaPlumeWorldCenter,
                .localUpUnit = undersideExplorer.up,
                .localEastUnit = undersideExplorer.east,
                .localSouthUnit = undersideExplorer.south,
                .plumeKind = engine::seismicMechanics::VolumetricPlumeKind::FissureDustAndVapor,
                .elapsedAgeSeconds = 1.2f,
                .totalLifetimeSeconds = 12.0f,
                .characteristicRadiusMeters = 420.0f,
                .characteristicHeightMeters = 600.0f,
                .peakTemperatureKelvin = 1950.0f,
                .surfaceGravityMetersPerSecondSquared = 9.81f,
                .atmosphericPressureScale = 1.0f,
                .dustDensityScale = 1.2f,
                .emergentMeltGlowTemperatureKelvin = 1850.0f,
                .dustMatteAlbedoRgb = {0.12f, 0.10f, 0.09f},
                .randomSeed = 807U,
            };
            const std::array<engine::seismicMechanics::VolumetricPlumeInstance, 1U> glowingPlumeSpan{glowingLavaPlume};
            const auto nightLavaPlumeFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, undersideExplorer, &oceanRelief, nightLayout,
                modernAtmosphere, overcastOptics, false, 320U, 200U, glowingPlumeSpan);

            // 4. #805 2-Channel Beer Volumetric Shadow Maps: overcast direct-sun extinction & VolumetricPlume shadow.
            const auto groundExplorer = makeTestSurfaceExplorer(true, 40.0, 0.40, -0.45, {180'000.0, 180'000.0});
            const auto clearGroundWarmup =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, groundExplorer,
                                                &snowRelief, daySunLayout, modernAtmosphere, clearOptics, false);
            const auto clearGroundFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, groundExplorer,
                                                &snowRelief, daySunLayout, modernAtmosphere, clearOptics, false);
            const auto overcastGroundFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, groundExplorer,
                                                &snowRelief, daySunLayout, modernAtmosphere, overcastOptics, false);

            // Place a dense dark ash plume along the sun vector directly between the Sun and the observed ground patch
            // (~80 m ahead of eye on ground -> plume placed 140 m up-sun so its Beer shadow lands right on screen).
            const auto groundView = engine::surfaceExplorer::readSurfaceExplorerView(
                groundExplorer, volumetricCloudTestPlanetRadiusMeters, &snowRelief);
            const glm::dvec3 observedGroundOffsetChart =
                glm::normalize(glm::dvec3{groundView.look.x, 0.0, groundView.look.z}) * 85.0;
            const glm::dvec3 sunLocalUnit = glm::normalize(glm::dvec3{
                glm::dot(glm::dvec3(daySunLayout.sunDirectionAndIrradianceScale), groundExplorer.east),
                glm::dot(glm::dvec3(daySunLayout.sunDirectionAndIrradianceScale), groundExplorer.up),
                glm::dot(glm::dvec3(daySunLayout.sunDirectionAndIrradianceScale), groundExplorer.south),
            });
            const glm::dvec3 shadowPlumeChartPoint = groundView.eyeMeters +
                                                     glm::dvec3{0.0, volumetricCloudTestPlanetRadiusMeters, 0.0} +
                                                     observedGroundOffsetChart + sunLocalUnit * 320.0;
            const engine::seismicMechanics::VolumetricPlumeInstance shadowCastingAshPlume{
                .worldCenterMeters =
                    engine::surfaceExplorer::surfaceDirectionToWorld(groundExplorer, shadowPlumeChartPoint),
                .localUpUnit = groundExplorer.up,
                .localEastUnit = groundExplorer.east,
                .localSouthUnit = groundExplorer.south,
                .plumeKind = engine::seismicMechanics::VolumetricPlumeKind::RockfallDustCloud,
                .elapsedAgeSeconds = 1.0f,
                .totalLifetimeSeconds = 20.0f,
                .characteristicRadiusMeters = 280.0f,
                .characteristicHeightMeters = 420.0f,
                .peakTemperatureKelvin = 310.0f,
                .surfaceGravityMetersPerSecondSquared = 9.81f,
                .atmosphericPressureScale = 1.0f,
                .dustDensityScale = 6.0f,
                .emergentMeltGlowTemperatureKelvin = 0.0f,
                .dustMatteAlbedoRgb = {0.06f, 0.06f, 0.06f},
                .randomSeed = 805U,
            };
            const std::array<engine::seismicMechanics::VolumetricPlumeInstance, 1U> ashPlumeSpan{shadowCastingAshPlume};
            const auto plumeShadowGroundFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, groundExplorer, &snowRelief, daySunLayout,
                modernAtmosphere, clearOptics, false, 320U, 200U, ashPlumeSpan);
            // Also verify ground-level plume Beer shadow strength in a sunlit break on a cloudy world (where
            // hasClouds == true and cloud shadow span >> plume height), ensuring plume occluders below cloudBase keep
            // plume-scale ramp thickness (~180 m) rather than being diluted by the 3+ km cloud span.
            auto sparseCloudOptics = brokenCloudOptics;
            sparseCloudOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.22f;
            const auto brokenCloudGroundFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, groundExplorer, &snowRelief, daySunLayout,
                modernAtmosphere, sparseCloudOptics, false, 320U, 200U);
            const auto brokenCloudPlumeShadowFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, groundExplorer, &snowRelief, daySunLayout,
                modernAtmosphere, sparseCloudOptics, false, 320U, 200U, ashPlumeSpan);

            // 5. #624 Interactive 3D Cloud Advection Impulses (dense moisture puff injection + wake hole carving).
            //    Use spherical altitude above planet datum for chartPositionMeters.y (VolumetricCloudImpulse contract).
            const auto flightExplorer = makeTestSurfaceExplorer(true, 2200.0, 0.35, 0.04, {0.0, 0.0});
            const auto flightView = engine::surfaceExplorer::readSurfaceExplorerView(
                flightExplorer, volumetricCloudTestPlanetRadiusMeters, &oceanRelief);
            const double flightObserverAltitudeMeters =
                glm::length(flightView.eyeMeters + glm::dvec3{0.0, volumetricCloudTestPlanetRadiusMeters, 0.0}) -
                volumetricCloudTestPlanetRadiusMeters;
            const glm::vec3 impulseTargetChartMeters{
                static_cast<float>(flightView.eyeMeters.x + flightView.look.x * 2600.0),
                static_cast<float>(flightObserverAltitudeMeters + flightView.look.y * 2600.0),
                static_cast<float>(flightView.eyeMeters.z + flightView.look.z * 2600.0),
            };
            surfaceRenderer.resetVolumetricCloudTemporalState();
            const auto flightBaselineFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, brokenCloudOptics, false, 320U, 200U, {}, {}, 0.0);

            const std::array<render::volumetricClouds::VolumetricCloudImpulse, 1U> densePuffImpulses{{
                {
                    .chartPositionMeters = impulseTargetChartMeters,
                    .radiusMeters = 1200.0f,
                    .velocityMetersPerSecond = {6.0f, 14.0f, 2.0f},
                    .vorticityStrengthPerSecond = 2.0f,
                    .moistureDelta = 0.98f,
                    .thermalBuoyancyMetersPerSecond = 24.0f,
                },
            }};
            surfaceRenderer.resetVolumetricCloudTemporalState();
            const auto flightPuffStepZero = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, brokenCloudOptics, false, 320U, 200U, {}, densePuffImpulses, 0.0);
            const auto flightPuffFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, brokenCloudOptics, false, 320U, 200U, {}, densePuffImpulses, 0.15);

            const std::array<render::volumetricClouds::VolumetricCloudImpulse, 1U> wakeCarveImpulses{{
                {
                    .chartPositionMeters = impulseTargetChartMeters,
                    .radiusMeters = 1400.0f,
                    .velocityMetersPerSecond = {0.0f, -8.0f, 0.0f},
                    .vorticityStrengthPerSecond = 3.0f,
                    .moistureDelta = -1.0f,
                    .thermalBuoyancyMetersPerSecond = -10.0f,
                },
            }};
            surfaceRenderer.resetVolumetricCloudTemporalState();
            const auto overcastBaselineFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, overcastOptics, false, 320U, 200U, {}, {}, 0.0);
            surfaceRenderer.resetVolumetricCloudTemporalState();
            const auto overcastCarvedStepZero = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, overcastOptics, false, 320U, 200U, {}, wakeCarveImpulses, 0.0);
            const auto overcastCarvedFrame = renderVolumetricCloudProbeFrame(
                headlessDevice, surfaceRenderer, skyTextures, flightExplorer, &oceanRelief, daySunLayout,
                modernAtmosphere, overcastOptics, false, 320U, 200U, {}, wakeCarveImpulses, 0.15);

            // 6. #624 4x4 Bayer Temporal Reprojection 16-frame convergence & 1440x900 GPU speedup + VRAM audit.
            surfaceRenderer.resetVolumetricCloudTemporalState();
            const auto nonTemporalReferenceFrame =
                renderVolumetricCloudProbeFrame(headlessDevice, surfaceRenderer, skyTextures, skyExplorer, nullptr,
                                                daySunLayout, modernAtmosphere, brokenCloudOptics, false, 640U, 360U);
            surfaceRenderer.resetVolumetricCloudTemporalState();
            PresentedFrame::Surface temporalConvergedFrame{nullptr, SDL_DestroySurface};
            bool temporalReprojectionEngaged = false;
            for (int frameIndex = 0; frameIndex < 16; ++frameIndex) {
                temporalConvergedFrame = renderVolumetricCloudProbeFrame(
                    headlessDevice, surfaceRenderer, skyTextures, skyExplorer, nullptr, daySunLayout, modernAtmosphere,
                    brokenCloudOptics, true, 640U, 360U, {}, {}, static_cast<double>(frameIndex) * 0.016);
                temporalReprojectionEngaged |=
                    surfaceRenderer.planetSurfaceSkyRenderer().lastFrameUsedTemporalReprojection();
            }

            const double fullResolution1440Milliseconds =
                measureCloudyFrameGpuMilliseconds(headlessDevice, surfaceRenderer, skyTextures, skyExplorer,
                                                  daySunLayout, modernAtmosphere, brokenCloudOptics, false);
            const double temporal1440Milliseconds =
                measureCloudyFrameGpuMilliseconds(headlessDevice, surfaceRenderer, skyTextures, skyExplorer,
                                                  daySunLayout, modernAtmosphere, brokenCloudOptics, true);
            const double clearSky1440Milliseconds =
                measureCloudyFrameGpuMilliseconds(headlessDevice, surfaceRenderer, skyTextures, skyExplorer,
                                                  daySunLayout, modernAtmosphere, clearOptics, true);
            const double cloudSystem1440DeltaMilliseconds = temporal1440Milliseconds - clearSky1440Milliseconds;

            const auto activeMemory = surfaceRenderer.allocatedGpuBytesBreakdown();
            const std::size_t activeNewCloudSystemBytes =
                activeMemory.volumetricCloudAdvectionBytes + activeMemory.terrainBounceRadianceMapBytes +
                activeMemory.volumetricBeerShadowMapBytes + activeMemory.planetSurfaceSkyBytes;
            constexpr std::size_t thirtyTwoMebibytes = 32U * 1024U * 1024U;

            if (vacuumFrame && snowWarmup && snowCloudFrame && oceanWarmup && oceanCloudFrame && desertWarmup &&
                desertCloudFrame && nightNoPlumeFrame && nightLavaPlumeFrame && clearGroundWarmup && clearGroundFrame &&
                overcastGroundFrame && plumeShadowGroundFrame && brokenCloudGroundFrame &&
                brokenCloudPlumeShadowFrame && flightBaselineFrame && flightPuffStepZero && flightPuffFrame &&
                overcastBaselineFrame && overcastCarvedStepZero && overcastCarvedFrame && nonTemporalReferenceFrame &&
                temporalConvergedFrame) {
                const auto snowPatch = measureSurfacePatchColor(*snowCloudFrame, 40, 20, 240, 80);
                const auto oceanPatch = measureSurfacePatchColor(*oceanCloudFrame, 40, 20, 240, 80);
                const auto desertPatch = measureSurfacePatchColor(*desertCloudFrame, 40, 20, 240, 80);
                const auto nightBasePatch = measureSurfacePatchColor(*nightNoPlumeFrame, 40, 20, 240, 80);
                const auto nightLavaPatch = measureSurfacePatchColor(*nightLavaPlumeFrame, 40, 20, 240, 80);

                const auto clearGroundPatch = measureSurfacePatchColor(*clearGroundFrame, 90, 90, 140, 70);
                const auto overcastGroundPatch = measureSurfacePatchColor(*overcastGroundFrame, 90, 90, 140, 70);
                const auto plumeShadowGroundPatch = measureSurfacePatchColor(*plumeShadowGroundFrame, 90, 90, 140, 70);
                const auto brokenCloudGroundPatch = measureSurfacePatchColor(*brokenCloudGroundFrame, 90, 90, 140, 70);
                const auto brokenCloudPlumeShadowPatch =
                    measureSurfacePatchColor(*brokenCloudPlumeShadowFrame, 90, 90, 140, 70);

                const double puffImpulseDelta =
                    computeMeanAbsoluteRgbDifference(*flightBaselineFrame, *flightPuffFrame, 96, 48, 128, 96);
                const double wakeCarveDelta =
                    computeMeanAbsoluteRgbDifference(*overcastBaselineFrame, *overcastCarvedFrame, 96, 48, 128, 96);
                const double temporalConvergenceError = computeMeanAbsoluteRgbDifference(
                    *nonTemporalReferenceFrame, *temporalConvergedFrame, 32, 16, 576, 200);

                const double snowRedOverBlue = snowPatch.meanRed / std::max(snowPatch.meanBlue, 1.0);
                const double desertRedOverBlue = desertPatch.meanRed / std::max(desertPatch.meanBlue, 1.0);

                std::printf("[volumetric-clouds] #811 mie=(exactErr=%.2e regErr=%.2e minGlory/90=%.2fx) "
                            "#807 bounce=(snowL=%.1f oceanL=%.1f desertR/B=%.3f snowR/B=%.3f nightBaseR=%.1f "
                            "nightLava=(R=%.1f,B=%.1f) vram=%zuB) "
                            "#805 beerShadow=(clearGndL=%.1f overcastGndL=%.1f plumeGndL=%.1f "
                            "cloudyBaseL=%.1f cloudyPlumeL=%.1f vram=%zuB) "
                            "#624 clouds=(puffDelta=%.2f carveDelta=%.2f rollbackOk=%d temporalEngaged=%d "
                            "temporalErr=%.2f gpu1440=(full=%.3fms temporal=%.3fms clear=%.3fms delta=%.3fms) "
                            "vram=(vacuum=%zuB active=%.2fMiB))\n",
                            worstExactNormalizationError, worstRegularizedNormalizationError, minimumGloryToSideRatio,
                            snowPatch.meanLuminance, oceanPatch.meanLuminance, desertRedOverBlue, snowRedOverBlue,
                            nightBasePatch.meanRed, nightLavaPatch.meanRed, nightLavaPatch.meanBlue,
                            activeMemory.terrainBounceRadianceMapBytes, clearGroundPatch.meanLuminance,
                            overcastGroundPatch.meanLuminance, plumeShadowGroundPatch.meanLuminance,
                            brokenCloudGroundPatch.meanLuminance, brokenCloudPlumeShadowPatch.meanLuminance,
                            activeMemory.volumetricBeerShadowMapBytes, puffImpulseDelta, wakeCarveDelta,
                            cancelRollbackPassed ? 1 : 0, temporalReprojectionEngaged ? 1 : 0, temporalConvergenceError,
                            fullResolution1440Milliseconds, temporal1440Milliseconds, clearSky1440Milliseconds,
                            cloudSystem1440DeltaMilliseconds, vacuumNewCloudSystemBytes,
                            static_cast<double>(activeNewCloudSystemBytes) / (1024.0 * 1024.0));

                const bool terrainBouncePassed = (activeMemory.terrainBounceRadianceMapBytes >= 32'768U) &&
                                                 (activeMemory.terrainBounceRadianceMapBytes <= 64U * 1024U) &&
                                                 (snowPatch.meanLuminance > oceanPatch.meanLuminance + 2.0) &&
                                                 (desertRedOverBlue > snowRedOverBlue + 0.03) &&
                                                 (nightLavaPatch.meanRed > nightBasePatch.meanRed + 2.0) &&
                                                 (nightLavaPatch.meanRed > nightLavaPatch.meanBlue * 1.25);

                const bool beerShadowMapPassed =
                    (activeMemory.volumetricBeerShadowMapBytes > 0U) &&
                    (activeMemory.volumetricBeerShadowMapBytes <= 540U * 1024U) &&
                    (clearGroundPatch.meanLuminance > 70.0) &&
                    (overcastGroundPatch.meanLuminance < clearGroundPatch.meanLuminance * 0.78) &&
                    (overcastGroundPatch.meanLuminance > 15.0) &&
                    (plumeShadowGroundPatch.meanLuminance < clearGroundPatch.meanLuminance - 2.5) &&
                    (brokenCloudPlumeShadowPatch.meanLuminance < brokenCloudGroundPatch.meanLuminance - 15.0);

                const bool multiLayerCloudsAndTemporalPassed =
                    cancelRollbackPassed && (vacuumNewCloudSystemBytes <= 1024U) &&
                    (activeNewCloudSystemBytes <= thirtyTwoMebibytes) && (puffImpulseDelta > 1.5) &&
                    (wakeCarveDelta > 1.0) && temporalReprojectionEngaged && (temporalConvergenceError < 4.5) &&
                    (temporal1440Milliseconds < fullResolution1440Milliseconds) &&
                    (cloudSystem1440DeltaMilliseconds <= 1.6);

                passed = miePhaseAnalyticalPassed && terrainBouncePassed && beerShadowMapPassed &&
                         multiLayerCloudsAndTemporalPassed;
            }
        }
        skyTextures.release();
        surfaceRenderer.release();
    }
    headlessDevice.shutdown();
    return passed;
}

} // namespace derivean::application::test

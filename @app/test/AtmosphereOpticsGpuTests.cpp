// Cohesive headless Metal GPU atmosphere-optics verification suite (2179 lines): validates vacuum invariance, modern
// 1 bar N2 blue Rayleigh sky/limb, daytime starfield washout vs. vacuum/eclipse star visibility, opaque overcast star
// and solar-disc extinction, 1440x900 daytime cloudy sky GPU frame budget, overhead 3D Perlin-Worley cumulus contrast
// with zero grain spikes, physical Moon-lit nocturnal volumetric clouds, golden-hour sunset terrain reddening & sky
// stratification, C0 pitch == 0, elevated-flight cloud-base & cirrus outer/inner-tangent continuity, cloud-base &
// cirrus altitude-crossing continuity, dual-crossing cumulus/cirrus depth ordering, mountain-altitude foreground
// cloud-terrain occlusion & horizon continuity, dual-crossing T_near < 0.004 solar-disc extinction, eye-level s = 0
// cloud-deck U-split continuity, high-altitude cirrus terrain-silhouette sharedCapScale continuity, terminator
// chromaticity smoothness, zero-disc/zero-sun NaN safety, zero cloud-edge quadrature halo, zero horizon wood-grain
// vertical slicing, dense Hadean sunset mist color harmony, particle-free CO2 optical control & Eddington
// zenith-to-horizon contrast, total solar eclipse sky darkening, shadow-boundary terrain aerial perspective,
// orbital/flat-map solar-path attenuation consistency, orbital solid-disc contrast & high-altitude fog stability,
// dense Hadean CO2/steam optically-thick sky/limb & volumetric clouds/fog, 2405 K magma-ocean day/night thermal
// underglow & floodlight-mode parity, and 4000 K silicate rock-vapor sky optics.
#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/fn/ComputeSurfaceDirectSunTransmittance.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"
#include "world/fn/SpectralRayleighOptics.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] simulation::columnAtmosphere::PlanetAtmosphereState buildSyntheticAtmosphereState(
    double nitrogenBars, double carbonDioxideBars, double waterVaporBars, double silicateVaporBars,
    double surfaceTemperatureKelvin, double condensedOceanMasses) noexcept {
    using namespace simulation::columnAtmosphere;
    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState state{};
    state.atmosphericNitrogenMassKilograms = nitrogenBars * massPerBar;
    state.atmosphericCarbonDioxideMassKilograms = carbonDioxideBars * massPerBar;
    state.atmosphericWaterVaporMassKilograms = waterVaporBars * massPerBar;
    state.atmosphericSilicateVaporMassKilograms = silicateVaporBars * massPerBar;
    state.condensedSurfaceWaterMassKilograms = condensedOceanMasses * earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(state, gravity, area, surfaceTemperatureKelvin, 0.10);
    return state;
}

[[nodiscard]] render::world::SpaceSkyLayout buildRealisticSpaceSkyLayoutWithSun(
    const glm::dvec3& sunDirectionUnit, bool alignMoonForTotalSolarEclipse = false,
    std::optional<glm::dvec3> explicitMoonEarthCenteredMeters = std::nullopt) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    constexpr double planetRadiusMeters = 6'371'000.0;
    auto configuration = makeInitialOrbitConfiguration();
    // Pin celestial starfield spin phase for a reproducible vacuum background behind the synthetic limb probe.
    configuration.initialSpinPhaseRadians = 0.0;
    const double modernSeconds = 4.568e9 * simulation::chronology::secondsPerJulianYear;
    auto sky = evaluatePlanetSkyAstronomy(configuration, {modernSeconds, 0.0});
    const glm::dvec3 normalizedSun = glm::normalize(sunDirectionUnit);
    const double sunDistance = glm::length(glm::dvec3{sky.earthCenteredSunPositionMeters.coordinateX,
                                                      sky.earthCenteredSunPositionMeters.coordinateY,
                                                      sky.earthCenteredSunPositionMeters.coordinateZ});
    sky.earthCenteredSunPositionMeters = {normalizedSun.x * sunDistance, normalizedSun.y * sunDistance,
                                          normalizedSun.z * sunDistance};
    if (explicitMoonEarthCenteredMeters) {
        sky.moon.earthCenteredPositionMeters = {explicitMoonEarthCenteredMeters->x, explicitMoonEarthCenteredMeters->y,
                                                explicitMoonEarthCenteredMeters->z};
    } else if (alignMoonForTotalSolarEclipse) {
        // Place Moon directly along the observer-to-Sun ray from explorer.up = +Y at perigee (~363,000 km) so the
        // lunar umbra covers the observer and atmospheric column above it cleanly.
        sky.moon.earthCenteredPositionMeters = {normalizedSun.x * 363'000'000.0,
                                                planetRadiusMeters + normalizedSun.y * 363'000'000.0,
                                                normalizedSun.z * 363'000'000.0};
    } else {
        // Place Moon on the opposite side of the planet so it never overlaps the sky or sunlit limb probe.
        sky.moon.earthCenteredPositionMeters = {-normalizedSun.x * 384'400'000.0, -normalizedSun.y * 384'400'000.0,
                                                -normalizedSun.z * 384'400'000.0};
    }
    return render::world::buildPlanetSpaceSkyLayout(sky, observeMoon(sky, {}),
                                                    observeSolarEclipse(sky, {}, planetRadiusMeters),
                                                    evaluateLunarEclipse(sky, planetRadiusMeters), planetRadiusMeters);
}

[[nodiscard]] PresentedFrame::Surface renderSurfaceSkyWithAtmosphereAtResolution(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics, std::uint32_t widthPixels,
    std::uint32_t heightPixels, std::optional<SDL_Rect> customViewport = std::nullopt) {
    constexpr double planetRadiusMeters = 6'371'000.0;

    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = static_cast<float>(
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = atmosphericOptics;
    options.viewport = customViewport;

    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = (customViewport && customViewport->w > 0 && customViewport->h > 0)
                                  ? (static_cast<float>(customViewport->w) / static_cast<float>(customViewport->h))
                                  : (static_cast<float>(widthPixels) / static_cast<float>(heightPixels));
    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] PresentedFrame::Surface renderSurfaceSkyWithAtmosphere(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics) {
    return renderSurfaceSkyWithAtmosphereAtResolution(graphicsDevice, renderer, skyTextures, explorer, relief,
                                                      skyLayout, atmosphereState, atmosphericOptics, 320U, 200U);
}

[[nodiscard]] double measureCloudySkyFrameMilliseconds(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics) {
    constexpr std::uint32_t benchmarkWidthPixels = 1440U;
    constexpr std::uint32_t benchmarkHeightPixels = 900U;
    constexpr int warmupFrameCount = 8;
    constexpr int measuredBatchCount = 3;
    constexpr int measuredFrameCount = 24;
    auto* device = graphicsDevice.deviceHandle();
    PresentedFrame benchmarkFrame;
    auto* renderTarget =
        benchmarkFrame.prepare(device, graphicsDevice.swapchainFormat(), benchmarkWidthPixels, benchmarkHeightPixels);
    auto* depthTarget = graphicsDevice.prepareDepthTarget(benchmarkWidthPixels, benchmarkHeightPixels);
    if (renderTarget == nullptr || depthTarget == nullptr) {
        return std::numeric_limits<double>::infinity();
    }

    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = static_cast<float>(
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = atmosphericOptics;
    const float aspectRatio = static_cast<float>(benchmarkWidthPixels) / static_cast<float>(benchmarkHeightPixels);

    const auto runBatch = [&](int frameCount, double& elapsedMilliseconds) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        bool drawnAll = true;
        for (int frameIndex = 0; frameIndex < frameCount && drawnAll; ++frameIndex) {
            drawnAll &= renderer.draw(commandBuffer, renderTarget, depthTarget, skyTextures, explorer, 6'371'000.0,
                                      aspectRatio, skyLayout, nullptr, options);
        }
        auto* fence = drawnAll ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
        if (!drawnAll) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        renderer.finishSubmission(fence != nullptr);
        if (fence == nullptr) {
            return false;
        }
        const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
        elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(device, fence);
        return waited;
    };

    double warmupMilliseconds = 0.0;
    if (!runBatch(warmupFrameCount, warmupMilliseconds)) {
        return std::numeric_limits<double>::infinity();
    }
    double bestMillisecondsPerFrame = std::numeric_limits<double>::infinity();
    for (int batchIndex = 0; batchIndex < measuredBatchCount; ++batchIndex) {
        double batchMilliseconds = 0.0;
        if (!runBatch(measuredFrameCount, batchMilliseconds)) {
            bestMillisecondsPerFrame = std::numeric_limits<double>::infinity();
            break;
        }
        bestMillisecondsPerFrame =
            std::min(bestMillisecondsPerFrame, batchMilliseconds / static_cast<double>(measuredFrameCount));
    }
    return bestMillisecondsPerFrame;
}

[[nodiscard]] PresentedFrame::Surface renderOrbitalGlobeWithAtmosphere(
    render::device::GraphicsDevice& graphicsDevice, SDL_GPUGraphicsPipeline* pipeline,
    const render::world::SpaceSkyTextures& skyTextures, render::world::ThermalGlobeStorageBuffers& storageBuffers,
    const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics, bool flatMap = false,
    glm::vec3 matteAlbedo = {0.08f, 0.08f, 0.08f}, glm::vec3 reliefGradient = {0.0f, 0.0f, 0.0f}) {
    constexpr std::uint32_t widthPixels = 512U;
    constexpr std::uint32_t heightPixels = 512U;

    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, 6'371'000.0);
    static std::uint64_t nextSyntheticBuildSerial = 1U;
    render::world::PlanetSurfaceMap syntheticMap{};
    syntheticMap.visualRevision = nextSyntheticBuildSerial;
    syntheticMap.buildSerial = nextSyntheticBuildSerial++;
    syntheticMap.grid = grid;
    syntheticMap.meanSurfaceRadiusMeters = 6'371'000.0;
    syntheticMap.meanSurfaceTemperatureKelvin = 285.0;
    syntheticMap.surfaceAtmosphericPressureScale =
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals;
    syntheticMap.atmosphericScaleHeightMeters = atmosphereState.scaleHeightMeters;
    syntheticMap.atmosphericOptics = atmosphericOptics;
    const std::size_t cellCount = grid ? grid->totalCellCount : 0U;
    syntheticMap.naturalAlbedoAndTemperature.assign(cellCount, glm::vec4{matteAlbedo, 285.0f});
    syntheticMap.surfaceReliefGradientsAndElevations.assign(cellCount, glm::vec4{reliefGradient, 0.0f});

    // Camera on +X axis at 3.0 R_planet with 0.80 rad vertical FOV -> solid limb projects to r = 214.1 px from (256,
    // 256), placing the physical ~10..80 km sunlit orbital atmosphere halo cleanly across r = 215..220 px.
    engine::camera::CameraState camera{};
    camera.orbitalAzimuthRadians = 0.0;
    camera.orbitalElevationRadians = 0.0f;
    camera.orbitalOrientation = engine::camera::orbitalOrientationFromSpherical(0.0, 0.0);
    camera.orbitalDistanceUnits = engine::camera::orbitalGlobeRenderRadius * 3.0f;
    camera.verticalFieldOfViewRadians = 0.80f;
    camera.orbitalDaylightEnabled = true;
    camera.orbitalFlatMapEnabled = flatMap;

    auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return render::world::drawThermalGlobe(
                                      commands, colorTarget, pipeline, skyTextures, storageBuffers, camera, 1.0f,
                                      285.0f, 0.94f, skyLayout, std::nullopt, &syntheticMap,
                                      engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, false,
                                      engine::camera::VectorOverlayMode::None, false);
                              });
    storageBuffers.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] PatchColorStatistics measureOrbitalSunlitLimbPeak(const SDL_Surface& surface, int centerX, int centerY,
                                                                int minimumRadiusPixels, int maximumRadiusPixels) {
    PatchColorStatistics peak{};
    for (int radius = minimumRadiusPixels; radius <= maximumRadiusPixels; ++radius) {
        const auto strip = measureSurfacePatchColor(surface, centerX + radius, centerY - 24, 1, 48);
        if (strip.meanLuminance > peak.meanLuminance) {
            peak = strip;
        }
    }
    return peak;
}

} // namespace

bool verifyAtmosphereOpticsGpu(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[atmosphere-optics] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        render::world::PlanetSurfaceRenderer surfaceRenderer;
        render::world::SpaceSkyTextures skyTextures;
        render::world::ThermalGlobeStorageBuffers globeBuffers;
        auto* globePipeline = render::world::acquireThermalGlobePipeline(headless, headless.swapchainFormat());
        if (surfaceRenderer.initialize(headless) && skyTextures.initialize(headless) &&
            globeBuffers.initialize(headless) && globePipeline != nullptr) {
            using namespace simulation::columnAtmosphere;
            constexpr double planetRadiusMeters = 6'371'000.0;

            // Camera looks upward +28 degrees above horizon, 90 degrees away from a 42-degree-high sunlit sky.
            const auto explorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 0.48);
            const auto relief = buildSyntheticSurfaceRelief(
                explorer, planetRadiusMeters, 2.0, 32U, 1U,
                [](double, double, double& elevation, float& temperature, glm::vec3& albedo) {
                    elevation = 0.0;
                    temperature = 285.0f;
                    albedo = {0.14f, 0.14f, 0.14f};
                });
            const auto daySunLayout = buildRealisticSpaceSkyLayoutWithSun({0.74, 0.67, 0.0}, false);
            const auto nightSunLayout = buildRealisticSpaceSkyLayoutWithSun({0.0, -0.80, 0.60}, false);
            const auto eclipseSunLayout = buildRealisticSpaceSkyLayoutWithSun({0.74, 0.67, 0.0}, true);
            // Camera at +X looks along -X; screen right is -Z, so sun at (0.30, 0.0, -0.95) lights the +X right limb!
            const auto orbitalSunLayout = buildRealisticSpaceSkyLayoutWithSun({0.30, 0.0, -0.95}, false);
            const auto lowHorizonExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 0.08);
            const auto highZenithExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 1.15);

            const PlanetAtmosphereState vacuumState{};
            const auto modernEarthState = buildSyntheticAtmosphereState(0.79, 0.0004, 0.012, 0.0, 288.0, 1.0);
            const auto particleFreeCarbonDioxideState = buildSyntheticAtmosphereState(0.0, 55.0, 0.0, 0.0, 400.0, 0.0);
            const auto hadeanSteamState = buildSyntheticAtmosphereState(0.93, 64.0, 4.3, 0.0, 453.0, 1.03);
            const auto magmaOcean2405KelvinState = buildSyntheticAtmosphereState(0.91, 55.0, 0.7, 0.001, 2405.0, 0.0);
            const auto silicateVaporState = buildSyntheticAtmosphereState(0.91, 55.0, 0.7, 13.0, 4000.0, 0.0);

            const auto vacuumOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                vacuumState, earthReferenceSurfaceGravityMetersPerSecondSquared, 0.0);
            const auto modernOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                modernEarthState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
            const auto pureCarbonDioxideOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                particleFreeCarbonDioxideState, earthReferenceSurfaceGravityMetersPerSecondSquared, 400.0);
            const auto hadeanOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                hadeanSteamState, earthReferenceSurfaceGravityMetersPerSecondSquared, 453.0);
            const auto magmaOcean2405KelvinOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                magmaOcean2405KelvinState, earthReferenceSurfaceGravityMetersPerSecondSquared, 2405.0);
            const auto silicateOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                silicateVaporState, earthReferenceSurfaceGravityMetersPerSecondSquared, 4000.0);
            auto presentLevelOzoneState = buildSyntheticAtmosphereState(0.0, 0.0, 0.0, 0.0, 288.0, 0.0);
            presentLevelOzoneState.atmosphericOxygenMassKilograms =
                earthReferenceOxygenPartialPressurePascals *
                (earthReferenceSurfaceAreaSquareMeters / earthReferenceSurfaceGravityMetersPerSecondSquared);
            refreshDerivedAtmosphereState(presentLevelOzoneState, earthReferenceSurfaceGravityMetersPerSecondSquared,
                                          earthReferenceSurfaceAreaSquareMeters, 288.0, 0.10);
            const auto presentLevelOzoneOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                presentLevelOzoneState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
            auto ozoneFreeReferenceState = presentLevelOzoneState;
            ozoneFreeReferenceState.ozoneColumnDobsonUnits = 0.0;
            const auto ozoneFreeReferenceOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                ozoneFreeReferenceState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
            const auto chappuisZero = render::world::computeChappuisOzoneAbsorptionOpticalDepthRgb(0.0);
            const auto chappuisThreeHundred = render::world::computeChappuisOzoneAbsorptionOpticalDepthRgb(300.0);
            const auto chappuisMaximumClamp = render::world::computeChappuisOzoneAbsorptionOpticalDepthRgb(3'000.0);
            const auto chappuisExtremeDouble = render::world::computeChappuisOzoneAbsorptionOpticalDepthRgb(1.0e300);

            const auto vacuumSky = renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer,
                                                                  relief, daySunLayout, vacuumState, vacuumOptics);
            const auto modernSky = renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer,
                                                                  relief, daySunLayout, modernEarthState, modernOptics);
            auto clearModernDayOptics = modernOptics;
            clearModernDayOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
            clearModernDayOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
            const auto clearModernSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, daySunLayout,
                                               modernEarthState, clearModernDayOptics);
            const auto eclipsedModernSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief,
                                               eclipseSunLayout, modernEarthState, modernOptics);
            const auto pureCarbonDioxideSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, daySunLayout,
                                               particleFreeCarbonDioxideState, pureCarbonDioxideOptics);
            const auto pureCarbonDioxideHorizonSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, lowHorizonExplorer, relief,
                                               daySunLayout, particleFreeCarbonDioxideState, pureCarbonDioxideOptics);
            const auto pureCarbonDioxideZenithSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, highZenithExplorer, relief,
                                               daySunLayout, particleFreeCarbonDioxideState, pureCarbonDioxideOptics);
            const auto hadeanSky = renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer,
                                                                  relief, daySunLayout, hadeanSteamState, hadeanOptics);
            const auto magmaOceanDaySky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, daySunLayout,
                                               magmaOcean2405KelvinState, magmaOcean2405KelvinOptics);
            const auto magmaOceanNightSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, nightSunLayout,
                                               magmaOcean2405KelvinState, magmaOcean2405KelvinOptics);
            const auto silicateSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, daySunLayout,
                                               silicateVaporState, silicateOptics);

            // High-altitude flight (115 km on modern Earth; 110 km vs 120 km straddling Hadean 114.91 km atmosphere
            // top, past float32 exp(h/H_fog) overflow) looking down at sunlit terrain verifies overflow-free ground fog
            // stability and C0 continuity across the 12 * H atmosphere top without snapping an opaque wall or popping.
            const auto highAltitudeExplorer = makeTestSurfaceExplorer(true, 115'000.0, 0.0, -0.95);
            const auto hadeanBelowTopExplorer = makeTestSurfaceExplorer(true, 110'000.0, 0.0, -0.95);
            const auto hadeanAboveTopExplorer = makeTestSurfaceExplorer(true, 120'000.0, 0.0, -0.95);
            const auto brightRelief = buildSyntheticSurfaceRelief(
                highAltitudeExplorer, planetRadiusMeters, 2.0, 32U, 1U,
                [](double, double, double& elevation, float& temperature, glm::vec3& albedo) {
                    elevation = 0.0;
                    temperature = 285.0f;
                    albedo = {0.42f, 0.42f, 0.42f};
                });
            const auto highAltitudeModernTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, highAltitudeExplorer,
                                               brightRelief, daySunLayout, modernEarthState, modernOptics);
            const auto hadeanBelowTopTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanBelowTopExplorer,
                                               brightRelief, daySunLayout, hadeanSteamState, hadeanOptics);
            const auto hadeanAboveTopTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanAboveTopExplorer,
                                               brightRelief, daySunLayout, hadeanSteamState, hadeanOptics);
            // Horizon continuity & dense-overcast non-blue-haze regression probe: at Alt 1.7 m under 64 bar Hadean
            // steam, distant horizon terrain must fade smoothly into the horizon sky (no black/orange rim and no fake
            // cyan-blue ground fog spike), and elevated flight (Alt 1.92 km) must show zero brightness step across
            // viewUpCosine == 0.0.
            const auto hadeanHorizonExplorer = makeTestSurfaceExplorer(true, 1.7, 0.0, 0.0);
            const auto hadeanFlightHorizonExplorer = makeTestSurfaceExplorer(true, 1920.0, 0.0, 0.0);
            const auto hadeanHorizonFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanHorizonExplorer,
                                               brightRelief, daySunLayout, hadeanSteamState, hadeanOptics);
            const auto hadeanFlightHorizonFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanFlightHorizonExplorer,
                                               brightRelief, daySunLayout, hadeanSteamState, hadeanOptics);
            // Dense 56-bar mid-distance (~1.5-3.5 km) dark-crust aerial perspective regression probes:
            // under 3-channel (680/550/440 nm) RGB Rayleigh optics, 56-bar CO2/magma-ocean paths aliased into a
            // greenish/olive-teal band (G/R ~ 0.71 on 2405 K magma ocean dark basalt slabs and G/R ~ 1.15-1.30 on
            // sunlit 56-bar CO2). Full-spectrum 8-band [380, 740] nm CIE 1931 Rayleigh optics must preserve warm
            // amber/ochre hues. Pair the 2405 K magma probe with foreground incandescent magma cracks (< 400 m) so
            // physical auto-exposure meters the authentic Year-0 magma-ocean range (~-4.3 EV) while rows 103..107 view
            // pure chilled 285 K dark basalt slabs at 1.5-3.5 km distance.
            const auto midDistanceHorizonExplorer = makeTestSurfaceExplorer(true, 45.0, 0.0, 0.0);
            const auto darkBasaltRelief = buildSyntheticSurfaceRelief(
                midDistanceHorizonExplorer, planetRadiusMeters, 2.0, 32U, 1U,
                [](double, double, double& elevation, float& temperature, glm::vec3& albedo) {
                    elevation = 0.0;
                    temperature = 285.0f;
                    albedo = {0.06f, 0.06f, 0.06f};
                });
            const auto magmaCrackedForegroundRelief = buildSyntheticSurfaceRelief(
                midDistanceHorizonExplorer, planetRadiusMeters, 40.0, 32U, 1U,
                [](double eastMeters, double southMeters, double& elevation, float& temperature, glm::vec3& albedo) {
                    elevation = 0.0;
                    const double horizontalDistanceMeters = std::hypot(eastMeters, southMeters);
                    const bool foregroundCrack = horizontalDistanceMeters < 400.0 &&
                                                 (std::fmod(std::abs(eastMeters) + std::abs(southMeters), 80.0) < 25.0);
                    temperature = foregroundCrack ? 2405.0f : 285.0f;
                    albedo = {0.06f, 0.06f, 0.06f};
                });
            const auto magmaMidDistanceFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, midDistanceHorizonExplorer, magmaCrackedForegroundRelief,
                nightSunLayout, magmaOcean2405KelvinState, magmaOcean2405KelvinOptics);
            const auto carbonDioxideMidDistanceFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, midDistanceHorizonExplorer, darkBasaltRelief, daySunLayout,
                particleFreeCarbonDioxideState, pureCarbonDioxideOptics);

            const auto vacuumGlobe = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, orbitalSunLayout, vacuumState, vacuumOptics);
            const auto modernGlobe = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, orbitalSunLayout, modernEarthState, modernOptics);
            const auto modernBrightGlobe =
                renderOrbitalGlobeWithAtmosphere(headless, globePipeline, skyTextures, globeBuffers, orbitalSunLayout,
                                                 modernEarthState, modernOptics, false, {0.48f, 0.48f, 0.48f});
            const auto hadeanGlobe = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, orbitalSunLayout, hadeanSteamState, hadeanOptics);

            // Orbital / flat-map solar-path atmospheric attenuation check: subsolar flat map at (lon=0, lat=0) -> +X
            // receives unattenuated sunlight in vacuum vs Beer-Lambert extinguished direct beam + diffuse fill under
            // 55 bar CO2 (proving orbital ThermalGlobe surface irradiance does not bypass atmospheric extinction).
            const auto subsolarFlatSunLayout = buildRealisticSpaceSkyLayoutWithSun({1.0, 0.0, 0.0}, false);
            const auto vacuumFlatSurface = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, subsolarFlatSunLayout, vacuumState, vacuumOptics,
                true, {0.50f, 0.50f, 0.50f});
            const auto pureCarbonDioxideFlatSurface = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, subsolarFlatSunLayout,
                particleFreeCarbonDioxideState, pureCarbonDioxideOptics, true, {0.50f, 0.50f, 0.50f});

            // Back-facing hillslope inside total lunar umbra on orbital flat map: Sun at 30 deg above +X horizon
            // (0.5, 0.8660254, 0) eclipsed by perigee Moon directly along the (+R_p, 0, 0) -> Sun ray. A steep
            // relief gradient (0, 1.35, 0) turns dot(shadingNormal, sun) <= 0 while horizonMask == 1; diffuse sky
            // irradiance MUST stay eclipsed identically to flat umbra terrain (no spurious daylight glow in umbra).
            const glm::dvec3 thirtyDegreeSun{0.5, 0.8660254037844386, 0.0};
            const glm::dvec3 umbraMoonAtPlusX{
                planetRadiusMeters + thirtyDegreeSun.x * 363'000'000.0,
                thirtyDegreeSun.y * 363'000'000.0,
                0.0,
            };
            const auto umbraFlatEclipseLayout =
                buildRealisticSpaceSkyLayoutWithSun(thirtyDegreeSun, false, umbraMoonAtPlusX);
            const auto flatUmbraSurface = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, umbraFlatEclipseLayout,
                particleFreeCarbonDioxideState, pureCarbonDioxideOptics, true, {0.50f, 0.50f, 0.50f},
                {0.0f, 0.0f, 0.0f});
            const auto backSlopeUmbraSurface = renderOrbitalGlobeWithAtmosphere(
                headless, globePipeline, skyTextures, globeBuffers, umbraFlatEclipseLayout,
                particleFreeCarbonDioxideState, pureCarbonDioxideOptics, true, {0.50f, 0.50f, 0.50f},
                {0.0f, 1.35f, 0.0f});

            // Sample-level terrain aerial-perspective lunar eclipse boundary check:
            // Observer at 10 km altitude looks East (+X) at -0.064 rad toward dark flat terrain 128..210 km East.
            // With Sun overhead (+Y) and a close Hadean Moon at 3.0 R_planet shifted +1,798 km East, the observer
            // (0 km) sits in 100% full sunlight while the distant terrain endpoint (128..210 km) sits inside 100%
            // total lunar umbra — proving sunlit foreground air scatters bright blue daylight across the boundary.
            const auto boundaryExplorer = makeTestSurfaceExplorer(true, 10'000.0, 0.5 * std::numbers::pi, -0.064);
            auto darkPlanetaryRelief = std::make_shared<engine::surfaceExplorer::PlanetarySurfaceRelief>();
            darkPlanetaryRelief->grid =
                world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, planetRadiusMeters);
            darkPlanetaryRelief->referenceRadiusMeters = planetRadiusMeters;
            const std::size_t darkCellCount = darkPlanetaryRelief->grid->totalCellCount;
            darkPlanetaryRelief->cellElevationsMeters.assign(darkCellCount, 0.0);
            darkPlanetaryRelief->cellSurfaceTemperaturesKelvin.assign(darkCellCount, 260.0f);
            darkPlanetaryRelief->cellMatteAlbedoRgb.assign(darkCellCount, {0.03f, 0.03f, 0.03f});
            darkPlanetaryRelief->isUniformElevation = true;
            darkPlanetaryRelief->isUniformTemperature = true;
            engine::surfaceExplorer::SurfaceRelief boundaryRelief{};
            boundaryRelief.reference.topLayer = 0;
            boundaryRelief.planetaryCells = darkPlanetaryRelief;
            boundaryRelief.sourceRunIdentity = 9U;
            boundaryRelief.sourceMatterRevision = 901U;
            boundaryRelief.baseRevision = 901U;
            boundaryRelief.revision = 901U;

            const auto shadowBoundaryLayout = buildRealisticSpaceSkyLayoutWithSun(
                {0.0, 1.0, 0.0}, false, glm::dvec3{1'798'000.0, 3.0 * planetRadiusMeters, 0.0});
            const auto fullUmbraBoundaryLayout = buildRealisticSpaceSkyLayoutWithSun(
                {0.0, 1.0, 0.0}, false, glm::dvec3{0.0, 3.0 * planetRadiusMeters, 0.0});
            const auto boundaryVacuumTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, boundaryExplorer, boundaryRelief,
                                               shadowBoundaryLayout, vacuumState, vacuumOptics);
            const auto boundaryModernTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, boundaryExplorer, boundaryRelief,
                                               shadowBoundaryLayout, modernEarthState, modernOptics);
            const auto fullUmbraModernTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, boundaryExplorer, boundaryRelief,
                                               fullUmbraBoundaryLayout, modernEarthState, modernOptics);

            // Golden-hour sunset probes (Sun at +2.5 deg above East +X horizon):
            // 1) Sunlit terrain receives Beer-Lambert golden-orange light (R > 1.45 * B, never white),
            // 2) Elevated sunset sky at Alt 693 m transitions smoothly across pitch == 0.0 (zero horizon band) with
            //    rich warm golden horizon melting upward into cooler Rayleigh upper sky,
            // 3) Single-loop cloud compositing eliminates cloud-edge quadrature halos (0.05% faint cloud vs clear sky),
            // 4) Dense 65 bar Hadean sunset near-ground mist stays warm amber (B <= 1.05 * R, zero cool-blue clash).
            const glm::dvec3 sunsetSunDirection = glm::normalize(glm::dvec3{0.999048, 0.043619, 0.0});
            const auto sunsetSunLayout = buildRealisticSpaceSkyLayoutWithSun(sunsetSunDirection, false);
            const auto sunsetTerrainExplorer = makeTestSurfaceExplorer(true, 20.0, 0.5 * std::numbers::pi, -0.35);
            const auto sunsetHorizonExplorer = makeTestSurfaceExplorer(true, 693.0, 0.5 * std::numbers::pi, 0.0);
            // Elevated flight at Alt 1,920 m looking 40 deg off the solar azimuth places the geometric horizon at
            // y = 104.1 (-1.40 deg), so rows y = 96..98 (+0.8 deg) and y = 101..102 (-0.4 deg) are both 100% pure sky
            // straddling pitch == 0.0 cleanly away from the solar disc.
            const auto sunsetPitchZeroExplorer =
                makeTestSurfaceExplorer(true, 1920.0, 0.5 * std::numbers::pi + 0.70, 0.0);
            const auto sunsetUpperSkyExplorer = makeTestSurfaceExplorer(true, 693.0, 0.5 * std::numbers::pi, 0.62);
            const auto hadeanSunsetMistExplorer = makeTestSurfaceExplorer(true, 20.0, 0.5 * std::numbers::pi, -0.08);
            auto clearModernOptics = modernOptics;
            clearModernOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
            clearModernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
            auto faintEdgeCloudOptics = clearModernOptics;
            faintEdgeCloudOptics.cloudDeckAltitudeCoverageAndExtinction = {1800.0f, 2400.0f, 0.55f, 1.0e-6f};
            // Post-sunset cervanky probe (Sun -1.2 deg below ground horizon): ground is already past sunset, while
            // ~8.1 km freezing-tropopause ice cirrus still catches grazing crimson Beer-Lambert sunlight!
            const glm::dvec3 postSunsetSunDirection = glm::normalize(glm::dvec3{0.999781, -0.020942, 0.0});
            const auto postSunsetSunLayout = buildRealisticSpaceSkyLayoutWithSun(postSunsetSunDirection, false);
            const auto cervankyExplorer =
                makeTestSurfaceExplorer(true, 20.0, 0.5 * std::numbers::pi, 0.30, {-50'000.0, -50'000.0});
            auto cirrusOnlyModernOptics = clearModernOptics;
            cirrusOnlyModernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry =
                modernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry;

            // Review regression probes:
            // 1) Elevated flight at Alt 10 km with modern Earth volumetric clouds straddling the cloud-base tangent
            //    pitch (-2.89 deg = -0.0504 rad, centered at y = 100) during +1 deg sunset (no open-sky seam).
            // 2) Terminator chromaticity continuity across -0.18 deg vs -0.20 deg sunset on terrain.
            // 3) Cirrus sheet altitude-crossing continuity (Alt 8,070 m vs 8,080 m looking -1.0 deg during -1.2 deg
            //    post-sunset twilight).
            // 4) Zero solar angular radius (solarDiscAndEclipseModes.x == 0.0) & zero sun vector NaN safety.
            const auto oneDegreeSunsetLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.999848, 0.017452, 0.0}), false);
            const auto cloudBaseTangentExplorer =
                makeTestSurfaceExplorer(true, 10'000.0, 0.5 * std::numbers::pi + 0.45, -0.0504);
            auto cloudsOnlyModernOptics = modernOptics;
            cloudsOnlyModernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
            const auto terminatorAboveLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.999995, -0.003142, 0.0}), false);
            const auto terminatorBelowLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.999994, -0.003491, 0.0}), false);
            const float cirrusAltitudeMeters = modernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.x;
            const auto cirrusBelowCrossingExplorer = makeTestSurfaceExplorer(
                true, static_cast<double>(cirrusAltitudeMeters) - 5.0, 0.5 * std::numbers::pi, -0.01745);
            const auto cirrusAboveCrossingExplorer = makeTestSurfaceExplorer(
                true, static_cast<double>(cirrusAltitudeMeters) + 5.0, 0.5 * std::numbers::pi, -0.01745);
            // Mid-latitude (30 deg N) probes for thin-shell cirrus outer/inner tangents at Alt 10 km, 3-layer
            // nearCirrus -> lowCumulus -> farCirrus depth ordering (Alt 8.5 km, pitch -2.2 deg), and low cloud-base
            // altitude crossing (cloudBase +/- 5 m, pitch -1.0 deg during -0.5 deg sunset). Derive the exact tangent
            // angles from cirrusAltitudeMeters and the authoritative eye radius, and compensate for row y = 100's
            // clip-space pixel center (y_ndc = -0.005 at 320x200, vertical FOV 62 deg).
            auto makeMidLatitudeExplorer = [](double altitudeMeters, double yawRadians, double pitchRadians) {
                auto midLatitudeExplorer = makeTestSurfaceExplorer(true, altitudeMeters, yawRadians, pitchRadians);
                const double latitudeRadians = 35.0 * std::numbers::pi / 180.0;
                midLatitudeExplorer.up =
                    glm::normalize(glm::dvec3{std::cos(latitudeRadians), std::sin(latitudeRadians), 0.0});
                midLatitudeExplorer.east = glm::dvec3{0.0, 0.0, 1.0};
                midLatitudeExplorer.south =
                    glm::normalize(glm::cross(midLatitudeExplorer.up, midLatitudeExplorer.east));
                return midLatitudeExplorer;
            };
            constexpr double cirrusSunlitAzimuthRadians = 260.0 * std::numbers::pi / 180.0;
            const auto cirrusTangentReferenceExplorer =
                makeMidLatitudeExplorer(10'000.0, cirrusSunlitAzimuthRadians, 0.0);
            const auto cirrusTangentReferenceView = engine::surfaceExplorer::readSurfaceExplorerView(
                cirrusTangentReferenceExplorer, planetRadiusMeters, &brightRelief);
            const double cirrusObserverRadiusMeters =
                glm::length(cirrusTangentReferenceView.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
            constexpr double cirrusShellHalfThicknessMeters = 400.0;
            const double cirrusInnerRadiusMeters =
                planetRadiusMeters +
                std::max(100.0, static_cast<double>(cirrusAltitudeMeters) - cirrusShellHalfThicknessMeters);
            const double cirrusOuterRadiusMeters =
                planetRadiusMeters + static_cast<double>(cirrusAltitudeMeters) + cirrusShellHalfThicknessMeters;
            const double cirrusOuterTangentPitchRadians =
                -std::acos(std::clamp(cirrusOuterRadiusMeters / cirrusObserverRadiusMeters, 0.0, 1.0));
            const double cirrusInnerTangentPitchRadians =
                -std::acos(std::clamp(cirrusInnerRadiusMeters / cirrusObserverRadiusMeters, 0.0, 1.0));
            const double centerRowPitchOffsetRadians = std::atan(-0.005 * std::tan(31.0 * std::numbers::pi / 180.0));
            const glm::dvec3 cirrusHorizontalWorldLook =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(cirrusTangentReferenceExplorer,
                                                                                cirrusTangentReferenceView.look));
            const glm::dvec3 cirrusHorizontalWorldRight =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(cirrusTangentReferenceExplorer,
                                                                                cirrusTangentReferenceView.right));
            // Place the Sun 4.5 deg below the 30 deg N horizon (well below the -3.21 deg limb at Alt 10 km, so zero
            // direct solar glare) and 10 deg off-azimuth (maximal forward-scattering cirrus contrast across the
            // inner tangent).
            const glm::dvec3 cirrusAzimuthalSunHorizontal = glm::normalize(
                cirrusHorizontalWorldLook * std::cos(0.174533) + cirrusHorizontalWorldRight * std::sin(0.174533));
            const auto midLatitudeCervankySunLayout = buildRealisticSpaceSkyLayoutWithSun(
                glm::normalize(cirrusAzimuthalSunHorizontal * std::cos(-0.078540) +
                               cirrusTangentReferenceExplorer.up * std::sin(-0.078540)),
                false);
            const auto cirrusOuterTangentExplorer = makeMidLatitudeExplorer(
                10'000.0, cirrusSunlitAzimuthRadians, cirrusOuterTangentPitchRadians - centerRowPitchOffsetRadians);
            // Straddle the exact inner tangent on active cirrus (yaw 279 deg) by +/-0.00012 rad (+/-0.007 deg) so all
            // 32 central columns (x = 144..175) at row y = 100 cross from 1-span to 2-span with active cirrus density.
            const double cirrusInnerCameraPitchRadians = cirrusInnerTangentPitchRadians - centerRowPitchOffsetRadians;
            const auto cirrusInnerAboveExplorer =
                makeMidLatitudeExplorer(10'000.0, cirrusSunlitAzimuthRadians, cirrusInnerCameraPitchRadians + 0.00012);
            const auto cirrusInnerBelowExplorer =
                makeMidLatitudeExplorer(10'000.0, cirrusSunlitAzimuthRadians, cirrusInnerCameraPitchRadians - 0.00012);
            const auto dualOrderExplorer = makeMidLatitudeExplorer(8'500.0, 172.0 * std::numbers::pi / 180.0, -0.03840);
            const float cloudBaseAltitudeMeters = modernOptics.cloudDeckAltitudeCoverageAndExtinction.x;
            const auto cloudBaseBelowExplorer = makeTestSurfaceExplorer(
                true, static_cast<double>(cloudBaseAltitudeMeters) - 5.0, 0.5 * std::numbers::pi, -0.01745);
            const auto cloudBaseAboveExplorer = makeTestSurfaceExplorer(
                true, static_cast<double>(cloudBaseAltitudeMeters) + 5.0, 0.5 * std::numbers::pi, -0.01745);
            const auto halfDegreeBelowSunsetLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.999962, -0.008727, 0.0}), false);
            // Live-screenshot regression probes:
            // 5) Dense 65 bar Hadean pitch == 0.0 monotonicity (no Eddington V-trough Mach band across sky/terrain).
            // 6) Close-range Alt 410 m sparse cumulus twilight probe (no un-eroded density <= 0.02 hollow halo ring).
            // 7) Grazing Alt 1.13 km sunset horizon cumulus probe (no IGN diagonal striping / Nyquist aliasing).
            const auto hadeanPitchZeroExplorer =
                makeTestSurfaceExplorer(true, 500.0, 0.5 * std::numbers::pi + 0.50, 0.0);
            const auto sparseCloudHaloExplorer = makeTestSurfaceExplorer(true, 410.0, 0.35, 0.48);
            auto sparseCloudsOnlyOptics = cloudsOnlyModernOptics;
            sparseCloudsOnlyOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.44f;
            const auto horizonCloudSamplingExplorer =
                makeTestSurfaceExplorer(true, 1130.0, 135.0 * std::numbers::pi / 180.0, 0.03, {150'000.0, 150'000.0});
            // 8) Opaque overcast transmittance probes: thick overcast deck must fully extinguish both nighttime
            //    1st-magnitude stars (0 leaked star spikes) and the daytime Solar photosphere disc (no ghost disc
            //    burning through opaque clouds from premature transmittance early-out).
            // 9) Dual-span flight continuity probes: 4th shell boundary cloud-top altitude crossing (cloudTop +/- 5 m
            //    at pitch -2.05 deg), elevated 10 km flight second-span onset (pitch -3.06 deg, yaw 150 deg), and
            //    exact +/-5e-6 rad volumetric cloud-base inner tangent straddle at cloud-top altitude during
            //    post-sunset alpenglow on an active Perlin-Worley cloud bank (yaw 115 deg; tighter than cirrus because
            //    2.6 km thick clouds lose ~33 km of physical sqrt(eps) chord length at +/-1.2e-4 rad).
            auto opaqueOvercastOptics = cloudsOnlyModernOptics;
            opaqueOvercastOptics.cloudDeckAltitudeCoverageAndExtinction.z = 1.0f;
            opaqueOvercastOptics.cloudDeckAltitudeCoverageAndExtinction.w = 0.025f;
            const auto opaqueSunDiscExplorer =
                makeTestSurfaceExplorer(true, 20.0, 0.5 * std::numbers::pi, std::atan2(0.67, 0.74));
            const double cloudTopAltitudeMeters =
                static_cast<double>(cloudsOnlyModernOptics.cloudDeckAltitudeCoverageAndExtinction.x) +
                static_cast<double>(cloudsOnlyModernOptics.cloudDeckAltitudeCoverageAndExtinction.y);
            const auto cloudTopBelowExplorer = makeTestSurfaceExplorer(
                true, cloudTopAltitudeMeters - 5.0, 20.0 * std::numbers::pi / 180.0, -2.05 * std::numbers::pi / 180.0);
            const auto cloudTopAboveExplorer = makeTestSurfaceExplorer(
                true, cloudTopAltitudeMeters + 5.0, 20.0 * std::numbers::pi / 180.0, -2.05 * std::numbers::pi / 180.0);
            const auto elevatedSecondSpanOnsetExplorer = makeTestSurfaceExplorer(
                true, 10'000.0, 150.0 * std::numbers::pi / 180.0, -3.06 * std::numbers::pi / 180.0);
            constexpr double cloudInnerAzimuthRadians = 135.0 * std::numbers::pi / 180.0;
            const auto cloudInnerReferenceExplorer = makeTestSurfaceExplorer(
                true, cloudTopAltitudeMeters, cloudInnerAzimuthRadians, 0.0, {150'000.0, 150'000.0});
            const auto cloudInnerReferenceView = engine::surfaceExplorer::readSurfaceExplorerView(
                cloudInnerReferenceExplorer, planetRadiusMeters, &brightRelief);
            const double cloudInnerObserverRadiusMeters =
                glm::length(cloudInnerReferenceView.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
            const double cloudInnerRadiusMeters = planetRadiusMeters + static_cast<double>(cloudBaseAltitudeMeters);
            const double cloudInnerTangentPitchRadians =
                -std::acos(std::clamp(cloudInnerRadiusMeters / cloudInnerObserverRadiusMeters, 0.0, 1.0));
            const double cloudInnerCameraPitchRadians = cloudInnerTangentPitchRadians - centerRowPitchOffsetRadians;
            const auto cloudInnerAboveExplorer =
                makeTestSurfaceExplorer(true, cloudTopAltitudeMeters, cloudInnerAzimuthRadians,
                                        cloudInnerCameraPitchRadians + 5.0e-6, {150'000.0, 150'000.0});
            const auto cloudInnerBelowExplorer =
                makeTestSurfaceExplorer(true, cloudTopAltitudeMeters, cloudInnerAzimuthRadians,
                                        cloudInnerCameraPitchRadians - 5.0e-6, {150'000.0, 150'000.0});
            const auto cloudyBudgetExplorer = makeTestSurfaceExplorer(true, 660.0, 0.35, 0.12);
            auto zeroDiscRadiusLayout = daySunLayout;
            zeroDiscRadiusLayout.solarDiscAndEclipseModes.x = 0.0f;

            const auto sunsetModernTerrain =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, sunsetTerrainExplorer,
                                               brightRelief, sunsetSunLayout, modernEarthState, clearModernOptics);
            const auto sunsetHorizonFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, sunsetHorizonExplorer,
                                               brightRelief, sunsetSunLayout, modernEarthState, clearModernOptics);
            const auto sunsetPitchZeroFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, sunsetPitchZeroExplorer,
                                               brightRelief, sunsetSunLayout, modernEarthState, clearModernOptics);
            const auto sunsetUpperSkyFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, sunsetUpperSkyExplorer,
                                               brightRelief, sunsetSunLayout, modernEarthState, clearModernOptics);
            const auto sunsetFaintCloudFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, sunsetHorizonExplorer,
                                               brightRelief, sunsetSunLayout, modernEarthState, faintEdgeCloudOptics);
            const auto hadeanSunsetMistFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanSunsetMistExplorer,
                                               brightRelief, sunsetSunLayout, hadeanSteamState, hadeanOptics);
            const auto cervankyClearFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, cervankyExplorer, brightRelief,
                                               postSunsetSunLayout, modernEarthState, clearModernOptics);
            const auto cervankyCirrusFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, cervankyExplorer, brightRelief,
                                               postSunsetSunLayout, modernEarthState, cirrusOnlyModernOptics);
            const auto cloudBaseTangentFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudBaseTangentExplorer, brightRelief, oneDegreeSunsetLayout,
                modernEarthState, cloudsOnlyModernOptics);
            const auto terminatorAboveFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, sunsetTerrainExplorer, brightRelief, terminatorAboveLayout,
                modernEarthState, clearModernOptics);
            const auto terminatorBelowFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, sunsetTerrainExplorer, brightRelief, terminatorBelowLayout,
                modernEarthState, clearModernOptics);
            const auto cirrusBelowCrossingFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusBelowCrossingExplorer, brightRelief, postSunsetSunLayout,
                modernEarthState, cirrusOnlyModernOptics);
            const auto cirrusAboveCrossingFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusAboveCrossingExplorer, brightRelief, postSunsetSunLayout,
                modernEarthState, cirrusOnlyModernOptics);
            const auto zeroDiscRadiusFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, brightRelief,
                                               zeroDiscRadiusLayout, modernEarthState, modernOptics);
            const auto cirrusOuterTangentFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusOuterTangentExplorer, brightRelief,
                midLatitudeCervankySunLayout, modernEarthState, cirrusOnlyModernOptics);
            const auto cirrusInnerClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusInnerAboveExplorer, brightRelief,
                midLatitudeCervankySunLayout, modernEarthState, clearModernOptics);
            const auto cirrusInnerAboveFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusInnerAboveExplorer, brightRelief,
                midLatitudeCervankySunLayout, modernEarthState, cirrusOnlyModernOptics);
            const auto cirrusInnerBelowFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusInnerBelowExplorer, brightRelief,
                midLatitudeCervankySunLayout, modernEarthState, cirrusOnlyModernOptics);
            const auto dualOrderFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, dualOrderExplorer, brightRelief,
                                               oneDegreeSunsetLayout, modernEarthState, modernOptics);
            const auto cloudBaseBelowFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudBaseBelowExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto cloudBaseAboveFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudBaseAboveExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto hadeanPitchZeroFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, hadeanPitchZeroExplorer,
                                               brightRelief, sunsetSunLayout, hadeanSteamState, hadeanOptics);
            const auto sparseCloudClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, sparseCloudHaloExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, clearModernOptics);
            const auto sparseCloudHaloFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, sparseCloudHaloExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, sparseCloudsOnlyOptics);
            const auto horizonCloudClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, horizonCloudSamplingExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, clearModernOptics);
            const auto horizonCloudSamplingFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, horizonCloudSamplingExplorer, brightRelief,
                halfDegreeBelowSunsetLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto opaqueOvercastNightFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, nightSunLayout,
                                               modernEarthState, opaqueOvercastOptics);
            const auto opaqueOvercastSunFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, opaqueSunDiscExplorer, relief,
                                               daySunLayout, modernEarthState, opaqueOvercastOptics);
            const auto cloudTopBelowFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, cloudTopBelowExplorer,
                                               brightRelief, daySunLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto cloudTopAboveFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, cloudTopAboveExplorer,
                                               brightRelief, daySunLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto elevatedSecondSpanOnsetFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, elevatedSecondSpanOnsetExplorer,
                                               brightRelief, daySunLayout, modernEarthState, cloudsOnlyModernOptics);
            const auto cloudInnerClearFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, cloudInnerAboveExplorer,
                                               brightRelief, postSunsetSunLayout, modernEarthState, clearModernOptics);
            const auto cloudInnerAboveFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudInnerAboveExplorer, brightRelief, postSunsetSunLayout,
                modernEarthState, cloudsOnlyModernOptics);
            const auto cloudInnerBelowFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudInnerBelowExplorer, brightRelief, postSunsetSunLayout,
                modernEarthState, cloudsOnlyModernOptics);
            // High-altitude low-orbit anti-solar twilight limb probe (Alt 150 km, Sun +8 deg behind the observer),
            // elevated 14 km horizon continuity probe (Sun +2 deg behind), and 14,990 m vs 15,010 m climb continuity
            // probe (eliminating both the detached BLUE->ORANGE->BLUE arc and the 10-15 km horizon snap).
            const double lowOrbitLimbHorizonPitchRadians =
                -std::acos(std::clamp(planetRadiusMeters / (planetRadiusMeters + 150'000.0), 0.0, 1.0));
            const auto lowOrbitAntiSolarLimbExplorer =
                makeTestSurfaceExplorer(true, 150'000.0, 0.5 * std::numbers::pi, lowOrbitLimbHorizonPitchRadians);
            const auto lowOrbitAntiSolarSunLayout = buildRealisticSpaceSkyLayoutWithSun(
                glm::normalize(glm::dvec3{-std::cos(8.0 * std::numbers::pi / 180.0),
                                          std::sin(8.0 * std::numbers::pi / 180.0), 0.0}),
                false);
            const auto lowOrbitAntiSolarLimbFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, lowOrbitAntiSolarLimbExplorer,
                                               darkPlanetaryRelief ? boundaryRelief : brightRelief,
                                               lowOrbitAntiSolarSunLayout, modernEarthState, clearModernOptics);
            const auto elevatedTwilightSunLayout = buildRealisticSpaceSkyLayoutWithSun(
                glm::normalize(glm::dvec3{-std::cos(2.0 * std::numbers::pi / 180.0),
                                          std::sin(2.0 * std::numbers::pi / 180.0), 0.0}),
                false);
            const double fourteenKilometerHorizonPitchRadians =
                -std::acos(std::clamp(planetRadiusMeters / (planetRadiusMeters + 14'000.0), 0.0, 1.0));
            const auto fourteenKilometerLimbExplorer =
                makeTestSurfaceExplorer(true, 14'000.0, 0.5 * std::numbers::pi, fourteenKilometerHorizonPitchRadians);
            const auto fourteenKilometerLimbFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, fourteenKilometerLimbExplorer,
                                               darkPlanetaryRelief ? boundaryRelief : brightRelief,
                                               elevatedTwilightSunLayout, modernEarthState, clearModernOptics);
            const double fifteenKilometerHorizonPitchRadians =
                -std::acos(std::clamp(planetRadiusMeters / (planetRadiusMeters + 15'000.0), 0.0, 1.0));
            const auto climbBelowFifteenExplorer =
                makeTestSurfaceExplorer(true, 14'990.0, 0.5 * std::numbers::pi, fifteenKilometerHorizonPitchRadians);
            const auto climbAboveFifteenExplorer =
                makeTestSurfaceExplorer(true, 15'010.0, 0.5 * std::numbers::pi, fifteenKilometerHorizonPitchRadians);
            const auto climbBelowFifteenFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, climbBelowFifteenExplorer,
                                               darkPlanetaryRelief ? boundaryRelief : brightRelief,
                                               elevatedTwilightSunLayout, modernEarthState, clearModernOptics);
            const auto climbAboveFifteenFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, climbAboveFifteenExplorer,
                                               darkPlanetaryRelief ? boundaryRelief : brightRelief,
                                               elevatedTwilightSunLayout, modernEarthState, clearModernOptics);
            // Vacuum solid-planet occluder probe: looking down at the solid planet disc (pitch = -1.20 rad at Alt 150
            // km, so the entire 62 deg vertical FOV sits well below the -0.215 rad limb) with empty chunk stream must
            // block background stars cleanly via occludedBySolidPlanet.
            const auto lowOrbitDownwardExplorer =
                makeTestSurfaceExplorer(true, 150'000.0, 0.5 * std::numbers::pi, -1.20);
            render::world::PlanetSurfaceDrawOptions vacuumOccluderOptions{};
            vacuumOccluderOptions.exposureAdaptationDeltaSeconds = 0.0f;
            vacuumOccluderOptions.surfaceAtmosphericPressureScale = 0.0f;
            vacuumOccluderOptions.atmosphericScaleHeightMeters = 8500.0f;
            vacuumOccluderOptions.atmosphericOptics = vacuumOptics;
            auto* occluderDepthTarget = headless.prepareDepthTarget(320U, 200U);
            const auto lowOrbitVacuumPlanetOccluderFrame =
                occluderDepthTarget != nullptr
                    ? readGpuImage(headless, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                                   [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                       return surfaceRenderer.draw(commands, colorTarget, occluderDepthTarget,
                                                                   skyTextures, lowOrbitDownwardExplorer,
                                                                   planetRadiusMeters, 320.0f / 200.0f, nightSunLayout,
                                                                   nullptr, vacuumOccluderOptions);
                                   })
                    : PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            surfaceRenderer.finishSubmission(static_cast<bool>(lowOrbitVacuumPlanetOccluderFrame));

            // 10) 3D Perlin-Worley volumetric cloud interactivity & quality probes:
            //     - Overhead daytime cumulus at Alt 12 m must exhibit genuine sculptural cauliflower luminance contrast
            //       while producing zero single-pixel dither grain spikes.
            //     - Full-Moon nocturnal volumetric clouds must brighten into cool silver-blue moonlight relative to
            //       an identical moonless night while remaining genuinely nocturnal.
            const auto overheadCumulusExplorer =
                makeTestSurfaceExplorer(true, 12.0, 0.35, 0.28, {230'000.0, 215'000.0});
            const auto overheadCumulusDayFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, overheadCumulusExplorer,
                                               brightRelief, daySunLayout, modernEarthState, modernOptics);
            auto moonlessNightLayout = nightSunLayout;
            moonlessNightLayout.moonDirectionAndAngularRadius = {0.0f, 0.0f, 0.0f, 0.0f};
            moonlessNightLayout.moonSunwardDirectionAndIrradianceScale = {0.0f, 0.0f, 0.0f, 0.0f};
            // Place a real un-eclipsed ~98%-lit gibbous/full Moon high (+50 deg elevation, well off Earth's shadow
            // cone and above the rowY = 64..112 cloud patch) via buildRealisticSpaceSkyLayoutWithSun so
            // solarDiscAndEclipseModes.z == 0.0f and lunar illumination is genuinely un-eclipsed. Also render the
            // anti-solar total-lunar-eclipse nightSunLayout (Moon at +53 deg elevation in Earth's umbra) as an
            // independent control proving a lunar eclipse physically dims moonlit clouds.
            const glm::dvec3 forwardMoonDirection = glm::normalize(glm::dvec3{0.22, 0.77, -0.60});
            const auto moonlitNightLayout =
                buildRealisticSpaceSkyLayoutWithSun({0.0, -0.80, 0.60}, false, forwardMoonDirection * 384'400'000.0);
            const auto moonlessNightCloudsFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, overheadCumulusExplorer, brightRelief, moonlessNightLayout,
                modernEarthState, cloudsOnlyModernOptics);
            const auto moonlitNightCloudsFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, overheadCumulusExplorer, brightRelief, moonlitNightLayout,
                modernEarthState, cloudsOnlyModernOptics);
            const auto eclipsedMoonNightCloudsFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, overheadCumulusExplorer,
                                               brightRelief, nightSunLayout, modernEarthState, cloudsOnlyModernOptics);

            // 11) Mountain / elevated-altitude foreground cloud-terrain occlusion & horizon continuity probes:
            //     Under a humid 2.61 bar, 285 K atmosphere (cloudBase ~ 1.56 km, cloudTop ~ 3.69 km):
            //     - At Alt 1,950 m (inside the lower cloud deck, matching a 2 km mountain or flight), looking directly
            //       across the geometric terrain horizon (-1.42 deg at row y = 100) through an active foreground cloud
            //       bank must transition seamlessly from sky (y = 98..99) to distant horizon terrain (y = 101..102)
            //       with zero razor-sharp dark cloud cut-off along the terrain silhouette.
            //     - At Alt 3,500 m (standing on a 3.5 km mountain peak looking down -0.10 rad across lower plains),
            //       foreground volumetric clouds lying between the peak and the distant plain MUST visibly scatter
            //       in front of the terrain (non-zero terrain cloud signal vs clear sky).
            const auto humidModerateAtmosphereState = buildSyntheticAtmosphereState(0.90, 1.70, 0.014, 0.0, 285.0, 1.0);
            const auto humidModerateOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                humidModerateAtmosphereState, earthReferenceSurfaceGravityMetersPerSecondSquared, 285.0);
            auto humidModerateClearOptics = humidModerateOptics;
            humidModerateClearOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
            humidModerateClearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
            auto humidModerateOvercastProbeOptics = humidModerateOptics;
            humidModerateOvercastProbeOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.78f;
            const auto humidModerateSunLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.82, 0.24, -0.52}), false);
            const double mountainHorizonPitchRadians =
                -std::acos(std::clamp(planetRadiusMeters / (planetRadiusMeters + 1950.0), 0.0, 1.0)) -
                centerRowPitchOffsetRadians;
            const auto mountainHorizonExplorer =
                makeTestSurfaceExplorer(true, 1950.0, 0.5 * std::numbers::pi + 0.35, mountainHorizonPitchRadians);
            const auto mountainHorizonCloudyFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, mountainHorizonExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateOvercastProbeOptics);
            const auto mountainHorizonClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, mountainHorizonExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateClearOptics);
            const auto mountainValleyExplorer =
                makeTestSurfaceExplorer(true, 3500.0, 0.5 * std::numbers::pi + 0.35, -0.10);
            const auto mountainValleyCloudyFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, mountainValleyExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateOvercastProbeOptics);
            const auto mountainValleyClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, mountainValleyExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateClearOptics);

            // 12) Dual-crossing cloud & cirrus review regression probes:
            //     a) Dual-crossing T_near < 0.004 disc extinction: minimal Rayleigh and zero Mie/absorption/fog so
            //        only the two cumulus crossings attenuate the dead-center photosphere-bright Moon disc; observer
            //        at Alt 3,200 m looking downward across a [1,200 m, 2,700 m] cloud deck with closest approach at
            //        Alt 1,100 m keeps firstSpan inside < 100 km and secondSpan inside < 240 km with T_near < 0.004
            //        and T_near * T_far < 1e-5 so dropping farCrossing leaks a bright disc ghost over the overcast
            //        ring in the same frame.
            //     b) Eye-level s = 0 grazing U-split inside the cloud deck (Alt 1,950 m, pitch = -8e-8 vs +8e-8 rad,
            //        observerProjectionMeters = -0.51 m vs +0.51 m) must remain C0-continuous without dropping
            //        farCrossing.
            //     c) Elevated Alt 8,600 m grazing high-cirrus silhouette over a 7,000 m plateau relief places both
            //        sky (y = 99) and unclipped terrain (y = 101) cirrus spans well inside 520 km, proving
            //        sharedCapScale is anchored to the unclipped shell rather than jumping ~2.3x across the terrain
            //        silhouette.
            const double dualCrossingObserverRadiusMeters = planetRadiusMeters + 3'200.0;
            const double dualCrossingClosestRadiusMeters = planetRadiusMeters + 1'100.0;
            const double dualCrossingCloudPitchRadians =
                -std::acos(std::clamp(dualCrossingClosestRadiusMeters / dualCrossingObserverRadiusMeters, 0.0, 1.0)) -
                centerRowPitchOffsetRadians;
            const auto dualCrossingOpaqueSunExplorer =
                makeTestSurfaceExplorer(true, 3'200.0, 135.0 * std::numbers::pi / 180.0, dualCrossingCloudPitchRadians);
            const auto dualCrossingOpaqueSunView = engine::surfaceExplorer::readSurfaceExplorerView(
                dualCrossingOpaqueSunExplorer, planetRadiusMeters, &brightRelief);
            const glm::dvec3 dualCrossingSunWorldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(dualCrossingOpaqueSunExplorer,
                                                                                dualCrossingOpaqueSunView.look));
            // Place the Sun at nadir (pure midnight so foreground cloud scattering is nocturnal) and an un-eclipsed
            // Moon dead-center along the dual-crossing view ray (observeMoon(sky, {}) computes direction from planet
            // center, so dualCrossingSunWorldDirection * 384,400 km aligns the Moon disc with exact 0.00 deg error)
            // with solar-photosphere-equivalent disc radiance via earthshine (which never alters cloud lighting).
            auto dualCrossingOpaqueMoonLayout = buildRealisticSpaceSkyLayoutWithSun(
                -dualCrossingOpaqueSunExplorer.up, false, dualCrossingSunWorldDirection * 384'400'000.0);
            dualCrossingOpaqueMoonLayout.moonDirectionAndAngularRadius.w = 0.0035f;
            dualCrossingOpaqueMoonLayout.moonEarthshineColorAndStrength = {1.0f, 1.0f, 1.0f, 100000.0f};
            auto dualCrossingOpaqueCloudOptics = cloudsOnlyModernOptics;
            dualCrossingOpaqueCloudOptics.rayleighOpticalDepthAndMieAsymmetry = {1.0e-5f, 1.0e-5f, 1.0e-5f, 0.0f};
            dualCrossingOpaqueCloudOptics.mieOpticalDepthAndMultiScatterWeight = {0.0f, 0.0f, 0.0f, 0.0f};
            dualCrossingOpaqueCloudOptics.absorptionOpticalDepthAndSkyIrradianceBoost = {0.0f, 0.0f, 0.0f, 0.0f};
            dualCrossingOpaqueCloudOptics.lowerBoundaryThermalRadianceAndFogExtinction = {0.0f, 0.0f, 0.0f, 0.0f};
            dualCrossingOpaqueCloudOptics.cloudDeckAltitudeCoverageAndExtinction = {1'200.0f, 1'500.0f, 1.0f,
                                                                                    0.000205f};
            const auto dualCrossingOpaqueSunFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, dualCrossingOpaqueSunExplorer, brightRelief,
                dualCrossingOpaqueMoonLayout, modernEarthState, dualCrossingOpaqueCloudOptics);
            // Off-disc dual-crossing inner-shell tangent continuity in the [0.005, 0.012] early-out taper band:
            // verifies single-span vs dual-span C0 continuity without double-tapering or phantom farCrossing layers.
            const auto dualCrossingTaperReferenceExplorer =
                makeTestSurfaceExplorer(true, 3'200.0, 135.0 * std::numbers::pi / 180.0, 0.0);
            const auto dualCrossingTaperReferenceView = engine::surfaceExplorer::readSurfaceExplorerView(
                dualCrossingTaperReferenceExplorer, planetRadiusMeters, &brightRelief);
            const double dualCrossingTaperObserverRadiusMeters =
                glm::length(dualCrossingTaperReferenceView.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
            const double dualCrossingTaperCameraPitchRadians =
                -std::acos(
                    std::clamp((planetRadiusMeters + 1'200.0) / dualCrossingTaperObserverRadiusMeters, 0.0, 1.0)) -
                centerRowPitchOffsetRadians;
            const auto dualCrossingTaperAboveExplorer = makeTestSurfaceExplorer(
                true, 3'200.0, 135.0 * std::numbers::pi / 180.0, dualCrossingTaperCameraPitchRadians + 5.0e-6);
            const auto dualCrossingTaperBelowExplorer = makeTestSurfaceExplorer(
                true, 3'200.0, 135.0 * std::numbers::pi / 180.0, dualCrossingTaperCameraPitchRadians - 5.0e-6);
            auto dualCrossingTaperCloudOptics = cloudsOnlyModernOptics;
            dualCrossingTaperCloudOptics.cloudDeckAltitudeCoverageAndExtinction = {1'200.0f, 1'500.0f, 1.0f, 0.00010f};
            const auto dualCrossingTaperClearFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, dualCrossingTaperAboveExplorer,
                                               brightRelief, postSunsetSunLayout, modernEarthState, clearModernOptics);
            const auto dualCrossingTaperAboveFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, dualCrossingTaperAboveExplorer, brightRelief,
                postSunsetSunLayout, modernEarthState, dualCrossingTaperCloudOptics);
            const auto dualCrossingTaperBelowFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, dualCrossingTaperBelowExplorer, brightRelief,
                postSunsetSunLayout, modernEarthState, dualCrossingTaperCloudOptics);

            const auto cloudDeckGrazingBelowZeroExplorer = makeTestSurfaceExplorer(
                true, 1950.0, 0.5 * std::numbers::pi + 0.35, -8.0e-8 - centerRowPitchOffsetRadians);
            const auto cloudDeckGrazingAboveZeroExplorer = makeTestSurfaceExplorer(
                true, 1950.0, 0.5 * std::numbers::pi + 0.35, 8.0e-8 - centerRowPitchOffsetRadians);
            const auto cloudDeckGrazingBelowZeroFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudDeckGrazingBelowZeroExplorer, brightRelief,
                humidModerateSunLayout, humidModerateAtmosphereState, humidModerateOvercastProbeOptics);
            const auto cloudDeckGrazingAboveZeroFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudDeckGrazingAboveZeroExplorer, brightRelief,
                humidModerateSunLayout, humidModerateAtmosphereState, humidModerateOvercastProbeOptics);
            const auto cloudDeckGrazingClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cloudDeckGrazingAboveZeroExplorer, brightRelief,
                humidModerateSunLayout, humidModerateAtmosphereState, humidModerateClearOptics);

            constexpr double cirrusPlateauElevationMeters = 7'000.0;
            constexpr double cirrusObserverAbovePlateauMeters = 1'600.0;
            auto elevatedPlateauPlanetaryRelief = std::make_shared<engine::surfaceExplorer::PlanetarySurfaceRelief>();
            elevatedPlateauPlanetaryRelief->grid =
                world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, planetRadiusMeters);
            elevatedPlateauPlanetaryRelief->referenceRadiusMeters = planetRadiusMeters;
            const std::size_t plateauCellCount = elevatedPlateauPlanetaryRelief->grid->totalCellCount;
            elevatedPlateauPlanetaryRelief->cellElevationsMeters.assign(plateauCellCount, cirrusPlateauElevationMeters);
            elevatedPlateauPlanetaryRelief->cellColumns.assign(
                plateauCellCount, engine::surfaceExplorer::makeSurfaceVoxelColumn(cirrusPlateauElevationMeters));
            elevatedPlateauPlanetaryRelief->cellSurfaceTemperaturesKelvin.assign(plateauCellCount, 275.0f);
            elevatedPlateauPlanetaryRelief->cellMatteAlbedoRgb.assign(plateauCellCount, {0.0f, 0.0f, 0.0f});
            engine::surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*elevatedPlateauPlanetaryRelief);
            engine::surfaceExplorer::SurfaceRelief elevatedPlateauRelief{};
            elevatedPlateauRelief.reference =
                engine::surfaceExplorer::makeSurfaceVoxelColumn(cirrusPlateauElevationMeters);
            elevatedPlateauRelief.planetaryCells = elevatedPlateauPlanetaryRelief;
            elevatedPlateauRelief.sourceRunIdentity = 12U;
            elevatedPlateauRelief.sourceMatterRevision = 1201U;
            elevatedPlateauRelief.baseRevision = 1201U;
            elevatedPlateauRelief.revision = 1201U;
            const double cirrusHorizonPitchRadians =
                -std::acos(std::clamp(
                    (planetRadiusMeters + cirrusPlateauElevationMeters) /
                        (planetRadiusMeters + cirrusPlateauElevationMeters + cirrusObserverAbovePlateauMeters),
                    0.0, 1.0)) -
                centerRowPitchOffsetRadians;
            const auto cirrusHorizonExplorer = makeMidLatitudeExplorer(
                cirrusObserverAbovePlateauMeters, cirrusSunlitAzimuthRadians, cirrusHorizonPitchRadians);
            const auto cirrusHorizonDaySunLayout =
                buildRealisticSpaceSkyLayoutWithSun(glm::normalize(cirrusAzimuthalSunHorizontal * std::cos(0.32) +
                                                                   cirrusTangentReferenceExplorer.up * std::sin(0.32)),
                                                    false);
            // Isolate pure high-cirrus scattering on a black 7 km plateau with minimal Rayleigh and zero Mie/fog so sky
            // (y = 99: firstSpan + secondSpan) and terrain (y = 101: firstSpan only) compare cirrus radiance directly
            // without atmospheric or terrain-albedo confounders.
            auto cirrusHorizonIsolatedOptics = cirrusOnlyModernOptics;
            cirrusHorizonIsolatedOptics.rayleighOpticalDepthAndMieAsymmetry = {1.0e-5f, 1.0e-5f, 1.0e-5f, 0.0f};
            cirrusHorizonIsolatedOptics.mieOpticalDepthAndMultiScatterWeight = {0.0f, 0.0f, 0.0f, 0.0f};
            cirrusHorizonIsolatedOptics.absorptionOpticalDepthAndSkyIrradianceBoost = {0.0f, 0.0f, 0.0f, 0.0f};
            cirrusHorizonIsolatedOptics.lowerBoundaryThermalRadianceAndFogExtinction = {0.0f, 0.0f, 0.0f, 0.0f};
            cirrusHorizonIsolatedOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.y = 0.25f;
            cirrusHorizonIsolatedOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 1.0f;
            auto cirrusHorizonIsolatedClearOptics = cirrusHorizonIsolatedOptics;
            cirrusHorizonIsolatedClearOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
            const auto cirrusHorizonCloudyFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusHorizonExplorer, elevatedPlateauRelief,
                cirrusHorizonDaySunLayout, modernEarthState, cirrusHorizonIsolatedOptics);
            const auto cirrusHorizonClearFrame = renderSurfaceSkyWithAtmosphere(
                headless, surfaceRenderer, skyTextures, cirrusHorizonExplorer, elevatedPlateauRelief,
                cirrusHorizonDaySunLayout, modernEarthState, cirrusHorizonIsolatedClearOptics);

            // 13) High-altitude top-down cloud anti-tiling variance & autocorrelation probe:
            //     At Alt 60 km looking nadir over ~110 km x 69 km of cloud deck, a 30 km tile period spans ~88 px and
            //     an unwarped 37 km tile spans ~108 px. Confirm rich cloud variance with broken periodic correlation.
            const auto antiTilingNadirExplorer =
                makeTestSurfaceExplorer(true, 60'000.0, 0.0, -1.55, {120'000.0, 120'000.0});
            auto antiTilingCloudOptics = cloudsOnlyModernOptics;
            antiTilingCloudOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.68f;
            const auto antiTilingCloudyFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, antiTilingNadirExplorer,
                                               boundaryRelief, daySunLayout, modernEarthState, antiTilingCloudOptics);
            const auto antiTilingClearFrame =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, antiTilingNadirExplorer,
                                               boundaryRelief, daySunLayout, modernEarthState, clearModernOptics);

            // 14) Half-resolution sky atmosphere+cloud upsampling verification (640x400 -> 320x200 offscreen layer):
            //     confirms mountain-horizon continuity, pitch==0 smoothness, and dual-crossing/overcast disc extinction
            //     with zero halos, seams, or transmittance leaks under bilinear optical-depth upsampling.
            const auto halfResolutionMountainCloudyFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                headless, surfaceRenderer, skyTextures, mountainHorizonExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateOvercastProbeOptics, 640U, 400U);
            const auto halfResolutionMountainClearFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                headless, surfaceRenderer, skyTextures, mountainHorizonExplorer, brightRelief, humidModerateSunLayout,
                humidModerateAtmosphereState, humidModerateClearOptics, 640U, 400U);
            const auto halfResolutionPitchZeroFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                headless, surfaceRenderer, skyTextures, sunsetPitchZeroExplorer, brightRelief, sunsetSunLayout,
                modernEarthState, clearModernOptics, 640U, 400U);
            const auto halfResolutionOpaqueSunFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                headless, surfaceRenderer, skyTextures, opaqueSunDiscExplorer, relief, daySunLayout, modernEarthState,
                opaqueOvercastOptics, 640U, 400U);
            const double halfResolutionDualCrossingPitchRadians =
                -std::acos(std::clamp(dualCrossingClosestRadiusMeters / dualCrossingObserverRadiusMeters, 0.0, 1.0));
            const auto halfResolutionDualCrossingExplorer = makeTestSurfaceExplorer(
                true, 3'200.0, 135.0 * std::numbers::pi / 180.0, halfResolutionDualCrossingPitchRadians);
            const auto halfResolutionDualCrossingView = engine::surfaceExplorer::readSurfaceExplorerView(
                halfResolutionDualCrossingExplorer, planetRadiusMeters, &brightRelief);
            const glm::dvec3 halfResolutionMoonWorldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(halfResolutionDualCrossingExplorer,
                                                                                halfResolutionDualCrossingView.look));
            auto halfResolutionDualCrossingMoonLayout = buildRealisticSpaceSkyLayoutWithSun(
                -halfResolutionDualCrossingExplorer.up, false, halfResolutionMoonWorldDirection * 384'400'000.0);
            halfResolutionDualCrossingMoonLayout.moonDirectionAndAngularRadius.w = 0.0035f;
            halfResolutionDualCrossingMoonLayout.moonEarthshineColorAndStrength = {1.0f, 1.0f, 1.0f, 100000.0f};
            const auto halfResolutionDualCrossingSunFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                headless, surfaceRenderer, skyTextures, halfResolutionDualCrossingExplorer, brightRelief,
                halfResolutionDualCrossingMoonLayout, modernEarthState, dualCrossingOpaqueCloudOptics, 640U, 400U);

            const double clearSkyMillisecondsPerFrame =
                measureCloudySkyFrameMilliseconds(headless, surfaceRenderer, skyTextures, cloudyBudgetExplorer,
                                                  daySunLayout, modernEarthState, clearModernOptics);
            const double modernCloudySkyMillisecondsPerFrame =
                measureCloudySkyFrameMilliseconds(headless, surfaceRenderer, skyTextures, cloudyBudgetExplorer,
                                                  daySunLayout, modernEarthState, modernOptics);
            const double hadeanCloudySkyMillisecondsPerFrame =
                measureCloudySkyFrameMilliseconds(headless, surfaceRenderer, skyTextures, cloudyBudgetExplorer,
                                                  daySunLayout, hadeanSteamState, hadeanOptics);

            const glm::vec4 cpuSunsetTransmittance = render::world::computeSurfaceDirectSunTransmittanceRgb(
                {0.0, planetRadiusMeters, 0.0}, sunsetSunDirection, planetRadiusMeters,
                modernEarthState.scaleHeightMeters,
                static_cast<float>(modernEarthState.surfacePressurePascals / standardAtmospherePascals), 0.00465,
                modernOptics);
            const glm::vec4 cpuVacuumTransmittance = render::world::computeSurfaceDirectSunTransmittanceRgb(
                {0.0, planetRadiusMeters, 0.0}, sunsetSunDirection, planetRadiusMeters, 8500.0, 0.0f, 0.00465,
                vacuumOptics);
            const glm::vec4 cpuDegenerateSunTransmittance = render::world::computeSurfaceDirectSunTransmittanceRgb(
                {0.0, planetRadiusMeters, 0.0}, {0.0, 0.0, 0.0}, planetRadiusMeters, 8500.0, 1.0f, 0.0, modernOptics);

            if (vacuumSky && modernSky && clearModernSky && eclipsedModernSky && pureCarbonDioxideSky &&
                pureCarbonDioxideHorizonSky && pureCarbonDioxideZenithSky && hadeanSky && magmaOceanDaySky &&
                magmaOceanNightSky && silicateSky && highAltitudeModernTerrain && hadeanBelowTopTerrain &&
                hadeanAboveTopTerrain && hadeanHorizonFrame && hadeanFlightHorizonFrame && magmaMidDistanceFrame &&
                carbonDioxideMidDistanceFrame && vacuumGlobe && modernGlobe && modernBrightGlobe && hadeanGlobe &&
                vacuumFlatSurface && pureCarbonDioxideFlatSurface && flatUmbraSurface && backSlopeUmbraSurface &&
                boundaryVacuumTerrain && boundaryModernTerrain && fullUmbraModernTerrain && sunsetModernTerrain &&
                sunsetHorizonFrame && sunsetPitchZeroFrame && sunsetUpperSkyFrame && sunsetFaintCloudFrame &&
                hadeanSunsetMistFrame && cervankyClearFrame && cervankyCirrusFrame && cloudBaseTangentFrame &&
                terminatorAboveFrame && terminatorBelowFrame && cirrusBelowCrossingFrame && cirrusAboveCrossingFrame &&
                zeroDiscRadiusFrame && cirrusOuterTangentFrame && cirrusInnerClearFrame && cirrusInnerAboveFrame &&
                cirrusInnerBelowFrame && dualOrderFrame && cloudBaseBelowFrame && cloudBaseAboveFrame &&
                hadeanPitchZeroFrame && sparseCloudClearFrame && sparseCloudHaloFrame && horizonCloudClearFrame &&
                horizonCloudSamplingFrame && opaqueOvercastNightFrame && opaqueOvercastSunFrame && cloudTopBelowFrame &&
                cloudTopAboveFrame && elevatedSecondSpanOnsetFrame && cloudInnerClearFrame && cloudInnerAboveFrame &&
                cloudInnerBelowFrame && lowOrbitAntiSolarLimbFrame && fourteenKilometerLimbFrame &&
                climbBelowFifteenFrame && climbAboveFifteenFrame && lowOrbitVacuumPlanetOccluderFrame &&
                overheadCumulusDayFrame && moonlessNightCloudsFrame && moonlitNightCloudsFrame &&
                eclipsedMoonNightCloudsFrame && mountainHorizonCloudyFrame && mountainHorizonClearFrame &&
                mountainValleyCloudyFrame && mountainValleyClearFrame && dualCrossingOpaqueSunFrame &&
                dualCrossingTaperClearFrame && dualCrossingTaperAboveFrame && dualCrossingTaperBelowFrame &&
                cloudDeckGrazingBelowZeroFrame && cloudDeckGrazingAboveZeroFrame && cloudDeckGrazingClearFrame &&
                cirrusHorizonCloudyFrame && cirrusHorizonClearFrame && antiTilingCloudyFrame && antiTilingClearFrame &&
                halfResolutionMountainCloudyFrame && halfResolutionMountainClearFrame && halfResolutionPitchZeroFrame &&
                halfResolutionOpaqueSunFrame && halfResolutionDualCrossingSunFrame) {
                const auto vacuumPatch = measureSurfacePatchColor(*vacuumSky, 100, 40, 120, 80);
                const auto modernPatch = measureSurfacePatchColor(*modernSky, 100, 40, 120, 80);
                const auto eclipsedPatch = measureSurfacePatchColor(*eclipsedModernSky, 100, 40, 120, 80);
                const auto pureCarbonDioxidePatch = measureSurfacePatchColor(*pureCarbonDioxideSky, 100, 40, 120, 80);
                const auto pureCarbonDioxideHorizonPatch =
                    measureSurfacePatchColor(*pureCarbonDioxideHorizonSky, 100, 40, 120, 40);
                const auto pureCarbonDioxideZenithPatch =
                    measureSurfacePatchColor(*pureCarbonDioxideZenithSky, 100, 40, 120, 80);
                const auto hadeanPatch = measureSurfacePatchColor(*hadeanSky, 100, 40, 120, 80);
                const auto magmaDayPatch = measureSurfacePatchColor(*magmaOceanDaySky, 100, 40, 120, 80);
                const auto magmaNightPatch = measureSurfacePatchColor(*magmaOceanNightSky, 100, 40, 120, 80);
                const auto silicatePatch = measureSurfacePatchColor(*silicateSky, 100, 40, 120, 80);
                const auto highAltitudeTerrainPatch =
                    measureSurfacePatchColor(*highAltitudeModernTerrain, 100, 90, 120, 80);
                const auto hadeanBelowTopPatch = measureSurfacePatchColor(*hadeanBelowTopTerrain, 100, 90, 120, 80);
                const auto hadeanAboveTopPatch = measureSurfacePatchColor(*hadeanAboveTopTerrain, 100, 90, 120, 80);
                const auto hadeanHorizonSkyPatch = measureSurfacePatchColor(*hadeanHorizonFrame, 100, 92, 120, 4);
                const auto hadeanHorizonTerrainPatch = measureSurfacePatchColor(*hadeanHorizonFrame, 100, 101, 120, 3);
                const auto hadeanFlightAboveZeroPatch =
                    measureSurfacePatchColor(*hadeanFlightHorizonFrame, 100, 93, 120, 5);
                const auto hadeanFlightBelowZeroPatch =
                    measureSurfacePatchColor(*hadeanFlightHorizonFrame, 100, 101, 120, 4);
                // Sample dark chilled basalt terrain ~1.5-3.5 km below the horizon (rows 103..107 at Alt 45 m, pitch
                // 0).
                const auto magmaMidDistanceTerrainPatch =
                    measureSurfacePatchColor(*magmaMidDistanceFrame, 80, 103, 160, 5);
                const auto carbonDioxideMidDistanceTerrainPatch =
                    measureSurfacePatchColor(*carbonDioxideMidDistanceFrame, 80, 103, 160, 5);
                const auto cpuVacuumSpectralTransmittance =
                    render::world::evaluateSpectralDirectSolarTransmittanceRgb(0.0, 0.0, 0.0, 0.0, {0.0, 0.0, 0.0});
                const auto cpuDenseCarbonDioxideTransmittance =
                    render::world::evaluateSpectralDirectSolarTransmittanceRgb(1.0, 0.0, 0.0, 13.5, {0.0, 0.0, 0.0});
                glm::vec4 planckShortBands{};
                glm::vec4 planckLongBands{};
                render::world::computePlanckBlackbodySpectralBands(2405.0, 1.0, planckShortBands, planckLongBands);
                const glm::dvec3 planck2405Projected = render::world::projectSpectralBandEightRadianceToRgb(
                    {glm::dvec4(planckShortBands), glm::dvec4(planckLongBands)});
                const glm::vec3 planck2405Reference = render::world::computePhysicalBlackbodyLinearColor(2405.0);
                glm::vec4 planck1800ShortBands{};
                glm::vec4 planck1800LongBands{};
                render::world::computePlanckBlackbodySpectralBands(1800.0, 1.0, planck1800ShortBands,
                                                                   planck1800LongBands);
                const glm::dvec3 planck1800Projected = render::world::projectSpectralBandEightRadianceToRgb(
                    {glm::dvec4(planck1800ShortBands), glm::dvec4(planck1800LongBands)});
                const double planck1800Luminance =
                    render::world::computeRec709LinearLuminance(glm::vec3(planck1800Projected));
                glm::vec4 coldShortBands{};
                glm::vec4 coldLongBands{};
                render::world::computePlanckBlackbodySpectralBands(550.0, 1.0, coldShortBands, coldLongBands);

                // Globe edge at 3.0 R_planet with 0.80 rad vertical FOV projects to 256 * tan(asin(1/3)) / tan(0.40) =
                // 214.1 px from center (256). Measure peak atmospheric halo outside the solid limb (r = 215..220 px)
                // AND interior sunlit solid-disc contrast (x = 310..370, y = 232..280) to prove zero fog overflow.
                const auto vacuumLimb = measureOrbitalSunlitLimbPeak(*vacuumGlobe, 256, 256, 215, 220);
                const auto vacuumSpace = measureOrbitalSunlitLimbPeak(*vacuumGlobe, 256, 256, 226, 232);
                const auto modernLimb = measureOrbitalSunlitLimbPeak(*modernGlobe, 256, 256, 215, 220);
                const auto hadeanLimb = measureOrbitalSunlitLimbPeak(*hadeanGlobe, 256, 256, 215, 220);
                const auto modernDarkDisc = measureSurfacePatchColor(*modernGlobe, 310, 232, 60, 48);
                const auto modernBrightDisc = measureSurfacePatchColor(*modernBrightGlobe, 310, 232, 60, 48);
                const auto hadeanDisc = measureSurfacePatchColor(*hadeanGlobe, 310, 232, 60, 48);
                const auto vacuumSubsolar = measureSurfacePatchColor(*vacuumFlatSurface, 232, 232, 48, 48);
                const auto pureCarbonDioxideSubsolar =
                    measureSurfacePatchColor(*pureCarbonDioxideFlatSurface, 232, 232, 48, 48);
                const auto flatUmbraPatch = measureSurfacePatchColor(*flatUmbraSurface, 248, 248, 16, 16);
                const auto backSlopeUmbraPatch = measureSurfacePatchColor(*backSlopeUmbraSurface, 248, 248, 16, 16);
                const auto boundaryVacuumPatch = measureSurfacePatchColor(*boundaryVacuumTerrain, 120, 100, 80, 6);
                const auto boundaryModernPatch = measureSurfacePatchColor(*boundaryModernTerrain, 120, 100, 80, 6);
                const auto fullUmbraModernPatch = measureSurfacePatchColor(*fullUmbraModernTerrain, 120, 100, 80, 6);
                const auto sunsetTerrainPatch = measureSurfacePatchColor(*sunsetModernTerrain, 100, 120, 120, 50);
                const auto sunsetRow98 = measureSurfacePatchColor(*sunsetPitchZeroFrame, 100, 98, 120, 1);
                const auto sunsetRow99 = measureSurfacePatchColor(*sunsetPitchZeroFrame, 100, 99, 120, 1);
                const auto sunsetRow100 = measureSurfacePatchColor(*sunsetPitchZeroFrame, 100, 100, 120, 1);
                const auto sunsetRow101 = measureSurfacePatchColor(*sunsetPitchZeroFrame, 100, 101, 120, 1);
                const double sunsetPitchZeroStepExcess =
                    std::abs((sunsetRow100.meanLuminance - sunsetRow99.meanLuminance) -
                             0.5 * ((sunsetRow99.meanLuminance - sunsetRow98.meanLuminance) +
                                    (sunsetRow101.meanLuminance - sunsetRow100.meanLuminance)));
                const auto sunsetHorizonGlow = measureSurfacePatchColor(*sunsetHorizonFrame, 100, 80, 120, 16);
                const auto sunsetUpperSkyPatch = measureSurfacePatchColor(*sunsetUpperSkyFrame, 100, 40, 120, 60);
                const auto sunsetFaintCloudPatch = measureSurfacePatchColor(*sunsetFaintCloudFrame, 100, 50, 120, 40);
                const auto sunsetClearSkyPatch = measureSurfacePatchColor(*sunsetHorizonFrame, 100, 50, 120, 40);
                const auto hadeanSunsetMistPatch = measureSurfacePatchColor(*hadeanSunsetMistFrame, 100, 110, 120, 35);
                const auto cervankyClearPatch = measureSurfacePatchColor(*cervankyClearFrame, 40, 20, 240, 140);
                const auto cervankyCirrusPatch = measureSurfacePatchColor(*cervankyCirrusFrame, 40, 20, 240, 140);
                const auto tangentRow98 = measureSurfacePatchColor(*cloudBaseTangentFrame, 80, 98, 160, 1);
                const auto tangentRow99 = measureSurfacePatchColor(*cloudBaseTangentFrame, 80, 99, 160, 1);
                const auto tangentRow100 = measureSurfacePatchColor(*cloudBaseTangentFrame, 80, 100, 160, 1);
                const auto tangentRow101 = measureSurfacePatchColor(*cloudBaseTangentFrame, 80, 101, 160, 1);
                const double cloudBaseTangentStepExcess =
                    std::abs((tangentRow100.meanLuminance - tangentRow99.meanLuminance) -
                             0.5 * ((tangentRow99.meanLuminance - tangentRow98.meanLuminance) +
                                    (tangentRow101.meanLuminance - tangentRow100.meanLuminance)));
                const auto terminatorAbovePatch = measureSurfacePatchColor(*terminatorAboveFrame, 100, 120, 120, 50);
                const auto terminatorBelowPatch = measureSurfacePatchColor(*terminatorBelowFrame, 100, 120, 120, 50);
                const double terminatorMaximumChannelDelta =
                    std::max({std::abs(terminatorAbovePatch.meanRed - terminatorBelowPatch.meanRed),
                              std::abs(terminatorAbovePatch.meanGreen - terminatorBelowPatch.meanGreen),
                              std::abs(terminatorAbovePatch.meanBlue - terminatorBelowPatch.meanBlue)});
                const auto cirrusBelowPatch = measureSurfacePatchColor(*cirrusBelowCrossingFrame, 80, 88, 160, 24);
                const auto cirrusAbovePatch = measureSurfacePatchColor(*cirrusAboveCrossingFrame, 80, 88, 160, 24);
                const auto zeroDiscPatch = measureSurfacePatchColor(*zeroDiscRadiusFrame, 100, 40, 120, 80);
                const auto measureHorizontalStepExcess = [](const SDL_Surface& surface) {
                    const auto row98 = measureSurfacePatchColor(surface, 80, 98, 160, 1);
                    const auto row99 = measureSurfacePatchColor(surface, 80, 99, 160, 1);
                    const auto row100 = measureSurfacePatchColor(surface, 80, 100, 160, 1);
                    const auto row101 = measureSurfacePatchColor(surface, 80, 101, 160, 1);
                    return std::abs((row100.meanLuminance - row99.meanLuminance) -
                                    0.5 * ((row99.meanLuminance - row98.meanLuminance) +
                                           (row101.meanLuminance - row100.meanLuminance)));
                };
                const double cirrusOuterTangentStepExcess = measureHorizontalStepExcess(*cirrusOuterTangentFrame);
                double cirrusInnerActiveSignalDelta = 0.0;
                double cirrusInnerPerColumnMaximumDelta = 0.0;
                for (int columnX = 144; columnX < 176; ++columnX) {
                    const auto clearPixel = measureSurfacePatchColor(*cirrusInnerClearFrame, columnX, 100, 1, 1);
                    const auto abovePixel = measureSurfacePatchColor(*cirrusInnerAboveFrame, columnX, 100, 1, 1);
                    const auto belowPixel = measureSurfacePatchColor(*cirrusInnerBelowFrame, columnX, 100, 1, 1);
                    cirrusInnerActiveSignalDelta =
                        std::max({cirrusInnerActiveSignalDelta, std::abs(abovePixel.meanRed - clearPixel.meanRed),
                                  std::abs(abovePixel.meanGreen - clearPixel.meanGreen),
                                  std::abs(abovePixel.meanBlue - clearPixel.meanBlue)});
                    cirrusInnerPerColumnMaximumDelta =
                        std::max({cirrusInnerPerColumnMaximumDelta, std::abs(belowPixel.meanRed - abovePixel.meanRed),
                                  std::abs(belowPixel.meanGreen - abovePixel.meanGreen),
                                  std::abs(belowPixel.meanBlue - abovePixel.meanBlue)});
                }
                const double dualOrderStepExcess = measureHorizontalStepExcess(*dualOrderFrame);
                const auto cloudBaseBelowPatch = measureSurfacePatchColor(*cloudBaseBelowFrame, 80, 88, 160, 24);
                const auto cloudBaseAbovePatch = measureSurfacePatchColor(*cloudBaseAboveFrame, 80, 88, 160, 24);
                const auto hadeanPitchRow98 = measureSurfacePatchColor(*hadeanPitchZeroFrame, 80, 98, 160, 1);
                const auto hadeanPitchRow99 = measureSurfacePatchColor(*hadeanPitchZeroFrame, 80, 99, 160, 1);
                const auto hadeanPitchRow100 = measureSurfacePatchColor(*hadeanPitchZeroFrame, 80, 100, 160, 1);
                const auto hadeanPitchRow101 = measureSurfacePatchColor(*hadeanPitchZeroFrame, 80, 101, 160, 1);
                const double hadeanPitchZeroStepExcess = measureHorizontalStepExcess(*hadeanPitchZeroFrame);
                // Measure detached bright halo filaments in sparse eroded cumulus (old density > 0.02 bug left bright
                // un-eroded rings surrounding empty eroded interiors) and horizontal high-frequency striping in grazing
                // horizon clouds (old IGN + un-bandlimited micro detail produced diagonal hatching).
                int sparseCloudActivePixels = 0;
                int detachedHaloPixelCount = 0;
                for (int rowY = 24; rowY < 176; ++rowY) {
                    for (int columnX = 24; columnX < 296; ++columnX) {
                        const double centerDelta = std::abs(
                            measureSurfacePatchColor(*sparseCloudHaloFrame, columnX, rowY, 1, 1).meanLuminance -
                            measureSurfacePatchColor(*sparseCloudClearFrame, columnX, rowY, 1, 1).meanLuminance);
                        if (centerDelta <= 2.5) {
                            continue;
                        }
                        ++sparseCloudActivePixels;
                        const double leftDelta = std::abs(
                            measureSurfacePatchColor(*sparseCloudHaloFrame, columnX - 4, rowY, 1, 1).meanLuminance -
                            measureSurfacePatchColor(*sparseCloudClearFrame, columnX - 4, rowY, 1, 1).meanLuminance);
                        const double rightDelta = std::abs(
                            measureSurfacePatchColor(*sparseCloudHaloFrame, columnX + 4, rowY, 1, 1).meanLuminance -
                            measureSurfacePatchColor(*sparseCloudClearFrame, columnX + 4, rowY, 1, 1).meanLuminance);
                        if (leftDelta < 0.6 && rightDelta < 0.6) {
                            ++detachedHaloPixelCount;
                        }
                    }
                }
                double horizonCloudMeanHighFrequency = 0.0;
                double horizonCloudVerticalSlicing = 0.0;
                int horizonCloudSampleCount = 0;
                int horizonCloudActivePixels = 0;
                for (int rowY = 82; rowY < 100; ++rowY) {
                    for (int columnX = 40; columnX < 280; ++columnX) {
                        const double leftDelta =
                            measureSurfacePatchColor(*horizonCloudSamplingFrame, columnX - 1, rowY, 1, 1)
                                .meanLuminance -
                            measureSurfacePatchColor(*horizonCloudClearFrame, columnX - 1, rowY, 1, 1).meanLuminance;
                        const double centerDelta =
                            measureSurfacePatchColor(*horizonCloudSamplingFrame, columnX, rowY, 1, 1).meanLuminance -
                            measureSurfacePatchColor(*horizonCloudClearFrame, columnX, rowY, 1, 1).meanLuminance;
                        const double rightDelta =
                            measureSurfacePatchColor(*horizonCloudSamplingFrame, columnX + 1, rowY, 1, 1)
                                .meanLuminance -
                            measureSurfacePatchColor(*horizonCloudClearFrame, columnX + 1, rowY, 1, 1).meanLuminance;
                        const double aboveDelta =
                            measureSurfacePatchColor(*horizonCloudSamplingFrame, columnX, rowY - 1, 1, 1)
                                .meanLuminance -
                            measureSurfacePatchColor(*horizonCloudClearFrame, columnX, rowY - 1, 1, 1).meanLuminance;
                        const double belowDelta =
                            measureSurfacePatchColor(*horizonCloudSamplingFrame, columnX, rowY + 1, 1, 1)
                                .meanLuminance -
                            measureSurfacePatchColor(*horizonCloudClearFrame, columnX, rowY + 1, 1, 1).meanLuminance;
                        if (std::abs(centerDelta) > 2.0) {
                            ++horizonCloudActivePixels;
                        }
                        horizonCloudMeanHighFrequency += std::abs(centerDelta - 0.5 * (leftDelta + rightDelta));
                        horizonCloudVerticalSlicing += std::abs(centerDelta - 0.5 * (aboveDelta + belowDelta));
                        ++horizonCloudSampleCount;
                    }
                }
                horizonCloudMeanHighFrequency /= static_cast<double>(std::max(horizonCloudSampleCount, 1));
                horizonCloudVerticalSlicing /= static_cast<double>(std::max(horizonCloudSampleCount, 1));
                auto countSinglePixelStarSpikes = [](const SDL_Surface& frame) {
                    int starSpikeCount = 0;
                    for (int rowY = 12; rowY < 170; ++rowY) {
                        for (int columnX = 12; columnX < 308; ++columnX) {
                            const double centerLuminance =
                                measureSurfacePatchColor(frame, columnX, rowY, 1, 1).meanLuminance;
                            const double neighborAverageLuminance =
                                0.25 * (measureSurfacePatchColor(frame, columnX - 1, rowY, 1, 1).meanLuminance +
                                        measureSurfacePatchColor(frame, columnX + 1, rowY, 1, 1).meanLuminance +
                                        measureSurfacePatchColor(frame, columnX, rowY - 1, 1, 1).meanLuminance +
                                        measureSurfacePatchColor(frame, columnX, rowY + 1, 1, 1).meanLuminance);
                            if (centerLuminance - neighborAverageLuminance > 6.0) {
                                ++starSpikeCount;
                            }
                        }
                    }
                    return starSpikeCount;
                };
                const int vacuumStarSpikeCount = countSinglePixelStarSpikes(*vacuumSky);
                const int eclipseStarSpikeCount = countSinglePixelStarSpikes(*eclipsedModernSky);
                // Check daytime starfield washout on cloud-free 1-bar sky so cumulus florets cannot mask or mimic
                // single-pixel star spikes.
                const int daytimeModernStarSpikeCount = countSinglePixelStarSpikes(*clearModernSky);
                const int opaqueOvercastNightStarSpikeCount = countSinglePixelStarSpikes(*opaqueOvercastNightFrame);
                const int lowOrbitSolidDiscStarSpikeCount =
                    countSinglePixelStarSpikes(*lowOrbitVacuumPlanetOccluderFrame);
                // Measure overhead cumulus sky rows strictly above the horizon (rowY = 12..135 at pitch +16 deg) so
                // foreground terrain voxels below rowY = 148 never mix into the sky grain count.
                int overheadCumulusStarSpikeCount = 0;
                for (int rowY = 12; rowY < 135; ++rowY) {
                    for (int columnX = 12; columnX < 308; ++columnX) {
                        const double centerLuminance =
                            measureSurfacePatchColor(*overheadCumulusDayFrame, columnX, rowY, 1, 1).meanLuminance;
                        const double neighborAverageLuminance =
                            0.25 *
                            (measureSurfacePatchColor(*overheadCumulusDayFrame, columnX - 1, rowY, 1, 1).meanLuminance +
                             measureSurfacePatchColor(*overheadCumulusDayFrame, columnX + 1, rowY, 1, 1).meanLuminance +
                             measureSurfacePatchColor(*overheadCumulusDayFrame, columnX, rowY - 1, 1, 1).meanLuminance +
                             measureSurfacePatchColor(*overheadCumulusDayFrame, columnX, rowY + 1, 1, 1).meanLuminance);
                        if (centerLuminance - neighborAverageLuminance > 6.0) {
                            ++overheadCumulusStarSpikeCount;
                        }
                    }
                }
                double overheadCumulusMeanLuminance = 0.0;
                double overheadCumulusSquaredLuminance = 0.0;
                int overheadCumulusPixelCount = 0;
                for (int rowY = 24; rowY < 116; ++rowY) {
                    for (int columnX = 24; columnX < 296; ++columnX) {
                        const double pixelLuminance =
                            measureSurfacePatchColor(*overheadCumulusDayFrame, columnX, rowY, 1, 1).meanLuminance;
                        overheadCumulusMeanLuminance += pixelLuminance;
                        overheadCumulusSquaredLuminance += pixelLuminance * pixelLuminance;
                        ++overheadCumulusPixelCount;
                    }
                }
                overheadCumulusMeanLuminance /= static_cast<double>(std::max(overheadCumulusPixelCount, 1));
                const double overheadCumulusLuminanceVariance = std::max(
                    0.0, overheadCumulusSquaredLuminance / static_cast<double>(std::max(overheadCumulusPixelCount, 1)) -
                             overheadCumulusMeanLuminance * overheadCumulusMeanLuminance);
                const double overheadCumulusStandardDeviation = std::sqrt(overheadCumulusLuminanceVariance);
                const auto moonlessNightCloudsPatch =
                    measureSurfacePatchColor(*moonlessNightCloudsFrame, 80, 64, 160, 48);
                const auto moonlitNightCloudsPatch =
                    measureSurfacePatchColor(*moonlitNightCloudsFrame, 80, 64, 160, 48);
                const auto eclipsedMoonNightCloudsPatch =
                    measureSurfacePatchColor(*eclipsedMoonNightCloudsFrame, 80, 64, 160, 48);
                const auto mountainHorizonSkyRow98 =
                    measureSurfacePatchColor(*mountainHorizonCloudyFrame, 40, 98, 240, 1);
                const auto mountainHorizonSkyRow99 =
                    measureSurfacePatchColor(*mountainHorizonCloudyFrame, 40, 99, 240, 1);
                const auto mountainHorizonTerrainRow101 =
                    measureSurfacePatchColor(*mountainHorizonCloudyFrame, 40, 101, 240, 1);
                const auto mountainHorizonTerrainRow102 =
                    measureSurfacePatchColor(*mountainHorizonCloudyFrame, 40, 102, 240, 1);
                const auto mountainHorizonClearSkyRow99 =
                    measureSurfacePatchColor(*mountainHorizonClearFrame, 40, 99, 240, 1);
                const auto mountainHorizonClearTerrainRow101 =
                    measureSurfacePatchColor(*mountainHorizonClearFrame, 40, 101, 240, 1);
                double mountainHorizonMaximumColumnSeamDelta = 0.0;
                double mountainHorizonActiveCloudDelta = 0.0;
                for (int columnX = 40; columnX < 280; ++columnX) {
                    const double skyPixel =
                        measureSurfacePatchColor(*mountainHorizonCloudyFrame, columnX, 99, 1, 1).meanLuminance;
                    const double terrainPixel =
                        measureSurfacePatchColor(*mountainHorizonCloudyFrame, columnX, 101, 1, 1).meanLuminance;
                    const double clearSkyPixel =
                        measureSurfacePatchColor(*mountainHorizonClearFrame, columnX, 99, 1, 1).meanLuminance;
                    mountainHorizonMaximumColumnSeamDelta =
                        std::max(mountainHorizonMaximumColumnSeamDelta, std::abs(terrainPixel - skyPixel));
                    mountainHorizonActiveCloudDelta =
                        std::max(mountainHorizonActiveCloudDelta, std::abs(skyPixel - clearSkyPixel));
                }
                const auto mountainValleyCloudyPatch =
                    measureSurfacePatchColor(*mountainValleyCloudyFrame, 40, 100, 240, 80);
                const auto mountainValleyClearPatch =
                    measureSurfacePatchColor(*mountainValleyClearFrame, 40, 100, 240, 80);
                const double mountainValleyTerrainCloudSignal =
                    std::abs(mountainValleyCloudyPatch.meanLuminance - mountainValleyClearPatch.meanLuminance);
                const double dualCrossingSunCoreLuminance =
                    measureSurfacePatchColor(*dualCrossingOpaqueSunFrame, 159, 99, 3, 3).meanLuminance;
                const double dualCrossingSunRingLuminance =
                    0.5 * (measureSurfacePatchColor(*dualCrossingOpaqueSunFrame, 155, 99, 3, 3).meanLuminance +
                           measureSurfacePatchColor(*dualCrossingOpaqueSunFrame, 163, 99, 3, 3).meanLuminance);
                const double dualCrossingSunDiscGhostExcess =
                    dualCrossingSunCoreLuminance - dualCrossingSunRingLuminance;
                double dualCrossingTaperActiveSignalDelta = 0.0;
                double dualCrossingTaperPerColumnMaximumDelta = 0.0;
                for (int columnX = 144; columnX < 176; ++columnX) {
                    const auto clearPixel = measureSurfacePatchColor(*dualCrossingTaperClearFrame, columnX, 100, 1, 1);
                    const auto abovePixel = measureSurfacePatchColor(*dualCrossingTaperAboveFrame, columnX, 100, 1, 1);
                    const auto belowPixel = measureSurfacePatchColor(*dualCrossingTaperBelowFrame, columnX, 100, 1, 1);
                    dualCrossingTaperActiveSignalDelta =
                        std::max({dualCrossingTaperActiveSignalDelta, std::abs(abovePixel.meanRed - clearPixel.meanRed),
                                  std::abs(abovePixel.meanGreen - clearPixel.meanGreen),
                                  std::abs(abovePixel.meanBlue - clearPixel.meanBlue)});
                    dualCrossingTaperPerColumnMaximumDelta = std::max(
                        {dualCrossingTaperPerColumnMaximumDelta, std::abs(belowPixel.meanRed - abovePixel.meanRed),
                         std::abs(belowPixel.meanGreen - abovePixel.meanGreen),
                         std::abs(belowPixel.meanBlue - abovePixel.meanBlue)});
                }
                double cloudDeckGrazingZeroCrossingMaximumDelta = 0.0;
                double cloudDeckGrazingActiveCloudDelta = 0.0;
                for (int columnX = 40; columnX < 280; ++columnX) {
                    const double belowZeroLuminance =
                        measureSurfacePatchColor(*cloudDeckGrazingBelowZeroFrame, columnX, 100, 1, 1).meanLuminance;
                    const double aboveZeroLuminance =
                        measureSurfacePatchColor(*cloudDeckGrazingAboveZeroFrame, columnX, 100, 1, 1).meanLuminance;
                    const double clearZeroLuminance =
                        measureSurfacePatchColor(*cloudDeckGrazingClearFrame, columnX, 100, 1, 1).meanLuminance;
                    cloudDeckGrazingZeroCrossingMaximumDelta = std::max(
                        cloudDeckGrazingZeroCrossingMaximumDelta, std::abs(belowZeroLuminance - aboveZeroLuminance));
                    cloudDeckGrazingActiveCloudDelta =
                        std::max(cloudDeckGrazingActiveCloudDelta, std::abs(aboveZeroLuminance - clearZeroLuminance));
                }
                const auto cirrusHorizonSkyRow99 = measureSurfacePatchColor(*cirrusHorizonCloudyFrame, 120, 99, 80, 1);
                const auto cirrusHorizonTerrainRow101 =
                    measureSurfacePatchColor(*cirrusHorizonCloudyFrame, 120, 101, 80, 1);
                const auto cirrusHorizonClearSkyRow99 =
                    measureSurfacePatchColor(*cirrusHorizonClearFrame, 120, 99, 80, 1);
                const auto cirrusHorizonClearTerrainRow101 =
                    measureSurfacePatchColor(*cirrusHorizonClearFrame, 120, 101, 80, 1);
                const double cirrusHorizonSkySignalLuminance =
                    cirrusHorizonSkyRow99.meanLuminance - cirrusHorizonClearSkyRow99.meanLuminance;
                const double cirrusHorizonTerrainSignalLuminance =
                    cirrusHorizonTerrainRow101.meanLuminance - cirrusHorizonClearTerrainRow101.meanLuminance;
                const double cirrusHorizonTerrainToSkyRatio =
                    cirrusHorizonTerrainSignalLuminance / std::max(cirrusHorizonSkySignalLuminance, 1.0e-3);

                constexpr int antiTilingStartX = 20;
                constexpr int antiTilingWidth = 280;
                constexpr int antiTilingStartY = 20;
                constexpr int antiTilingHeight = 160;
                std::vector<double> antiTilingDetrended(static_cast<std::size_t>(antiTilingWidth * antiTilingHeight),
                                                        0.0);
                double antiTilingSignalSum = 0.0;
                double antiTilingSignalSquaredSum = 0.0;
                const double halfRowIndex = 0.5 * static_cast<double>(antiTilingWidth - 1);
                double rowXVarianceSum = 0.0;
                for (int offsetX = 0; offsetX < antiTilingWidth; ++offsetX) {
                    const double centeredX = static_cast<double>(offsetX) - halfRowIndex;
                    rowXVarianceSum += centeredX * centeredX;
                }
                for (int offsetY = 0; offsetY < antiTilingHeight; ++offsetY) {
                    double rowMean = 0.0;
                    double rowSlopeNumerator = 0.0;
                    for (int offsetX = 0; offsetX < antiTilingWidth; ++offsetX) {
                        const double signal =
                            measureSurfacePatchColor(*antiTilingCloudyFrame, antiTilingStartX + offsetX,
                                                     antiTilingStartY + offsetY, 1, 1)
                                .meanLuminance -
                            measureSurfacePatchColor(*antiTilingClearFrame, antiTilingStartX + offsetX,
                                                     antiTilingStartY + offsetY, 1, 1)
                                .meanLuminance;
                        antiTilingDetrended[static_cast<std::size_t>(offsetY) *
                                                static_cast<std::size_t>(antiTilingWidth) +
                                            static_cast<std::size_t>(offsetX)] = signal;
                        antiTilingSignalSum += signal;
                        antiTilingSignalSquaredSum += signal * signal;
                        rowMean += signal;
                        rowSlopeNumerator += (static_cast<double>(offsetX) - halfRowIndex) * signal;
                    }
                    rowMean /= static_cast<double>(antiTilingWidth);
                    const double rowSlope = rowSlopeNumerator / std::max(rowXVarianceSum, 1.0);
                    for (int offsetX = 0; offsetX < antiTilingWidth; ++offsetX) {
                        antiTilingDetrended[static_cast<std::size_t>(offsetY) *
                                                static_cast<std::size_t>(antiTilingWidth) +
                                            static_cast<std::size_t>(offsetX)] -=
                            rowMean + rowSlope * (static_cast<double>(offsetX) - halfRowIndex);
                    }
                }
                const double antiTilingPixelCount = static_cast<double>(antiTilingWidth * antiTilingHeight);
                const double antiTilingMean = antiTilingSignalSum / antiTilingPixelCount;
                const double antiTilingStandardDeviation = std::sqrt(
                    std::max(0.0, antiTilingSignalSquaredSum / antiTilingPixelCount - antiTilingMean * antiTilingMean));
                const auto measurePeakHorizontalCorrelation = [&](int minimumLagPixels, int maximumLagPixels) {
                    double peakCorrelation = -1.0;
                    for (int lagPixels = minimumLagPixels; lagPixels <= maximumLagPixels; ++lagPixels) {
                        double dotProduct = 0.0;
                        double leftEnergy = 0.0;
                        double rightEnergy = 0.0;
                        for (int offsetY = 0; offsetY < antiTilingHeight; ++offsetY) {
                            const std::size_t rowBase =
                                static_cast<std::size_t>(offsetY) * static_cast<std::size_t>(antiTilingWidth);
                            for (int offsetX = 0; offsetX + lagPixels < antiTilingWidth; ++offsetX) {
                                const double leftValue =
                                    antiTilingDetrended[rowBase + static_cast<std::size_t>(offsetX)];
                                const double rightValue =
                                    antiTilingDetrended[rowBase + static_cast<std::size_t>(offsetX) +
                                                        static_cast<std::size_t>(lagPixels)];
                                dotProduct += leftValue * rightValue;
                                leftEnergy += leftValue * leftValue;
                                rightEnergy += rightValue * rightValue;
                            }
                        }
                        const double denominator = std::sqrt(leftEnergy * rightEnergy);
                        if (denominator > 1.0e-6) {
                            peakCorrelation = std::max(peakCorrelation, dotProduct / denominator);
                        }
                    }
                    return peakCorrelation;
                };
                const double antiTilingPeakThirtyKilometerCorrelation = measurePeakHorizontalCorrelation(78, 98);
                const double antiTilingPeakThirtySevenKilometerCorrelation = measurePeakHorizontalCorrelation(99, 118);

                const auto halfResolutionMountainSkyRow198 =
                    measureSurfacePatchColor(*halfResolutionMountainCloudyFrame, 80, 198, 480, 1);
                const auto halfResolutionMountainTerrainRow202 =
                    measureSurfacePatchColor(*halfResolutionMountainCloudyFrame, 80, 202, 480, 1);
                double halfResolutionMountainMaxColumnSeam = 0.0;
                double halfResolutionMountainActiveCloudDelta = 0.0;
                for (int columnX = 80; columnX < 560; ++columnX) {
                    const double skyPixel =
                        measureSurfacePatchColor(*halfResolutionMountainCloudyFrame, columnX, 198, 1, 1).meanLuminance;
                    const double terrainPixel =
                        measureSurfacePatchColor(*halfResolutionMountainCloudyFrame, columnX, 202, 1, 1).meanLuminance;
                    const double clearSkyPixel =
                        measureSurfacePatchColor(*halfResolutionMountainClearFrame, columnX, 198, 1, 1).meanLuminance;
                    halfResolutionMountainMaxColumnSeam =
                        std::max(halfResolutionMountainMaxColumnSeam, std::abs(terrainPixel - skyPixel));
                    halfResolutionMountainActiveCloudDelta =
                        std::max(halfResolutionMountainActiveCloudDelta, std::abs(skyPixel - clearSkyPixel));
                }
                const auto halfResolutionPitchRow198 =
                    measureSurfacePatchColor(*halfResolutionPitchZeroFrame, 200, 198, 240, 1);
                const auto halfResolutionPitchRow199 =
                    measureSurfacePatchColor(*halfResolutionPitchZeroFrame, 200, 199, 240, 1);
                const auto halfResolutionPitchRow200 =
                    measureSurfacePatchColor(*halfResolutionPitchZeroFrame, 200, 200, 240, 1);
                const auto halfResolutionPitchRow201 =
                    measureSurfacePatchColor(*halfResolutionPitchZeroFrame, 200, 201, 240, 1);
                const double halfResolutionPitchZeroStepExcess = std::abs(
                    (halfResolutionPitchRow200.meanLuminance - halfResolutionPitchRow199.meanLuminance) -
                    0.5 * ((halfResolutionPitchRow199.meanLuminance - halfResolutionPitchRow198.meanLuminance) +
                           (halfResolutionPitchRow201.meanLuminance - halfResolutionPitchRow200.meanLuminance)));
                const double halfResolutionOpaqueSunCore =
                    measureSurfacePatchColor(*halfResolutionOpaqueSunFrame, 318, 198, 5, 5).meanLuminance;
                const double halfResolutionOpaqueSunRing =
                    0.5 * (measureSurfacePatchColor(*halfResolutionOpaqueSunFrame, 310, 198, 5, 5).meanLuminance +
                           measureSurfacePatchColor(*halfResolutionOpaqueSunFrame, 326, 198, 5, 5).meanLuminance);
                const double halfResolutionOpaqueSunGhost = halfResolutionOpaqueSunCore - halfResolutionOpaqueSunRing;
                const double halfResolutionDualCrossingCore =
                    measureSurfacePatchColor(*halfResolutionDualCrossingSunFrame, 318, 198, 5, 5).meanLuminance;
                const double halfResolutionDualCrossingRing =
                    0.5 * (measureSurfacePatchColor(*halfResolutionDualCrossingSunFrame, 310, 198, 5, 5).meanLuminance +
                           measureSurfacePatchColor(*halfResolutionDualCrossingSunFrame, 326, 198, 5, 5).meanLuminance);
                const double halfResolutionDualCrossingGhost =
                    halfResolutionDualCrossingCore - halfResolutionDualCrossingRing;
                // Sample vertical limb band above the curved horizon (rows y = 90..99, tangAlt ~ +18..+1 km):
                // verify every sunlit Rayleigh limb row remains cool blue (meanBlue > meanRed, zero orange arc
                // inversion) and transitions smoothly across the geometric horizon at both 150 km and 14 km.
                double lowOrbitLimbMaximumRedOverBlue = 0.0;
                double lowOrbitLimbPeakBlue = 0.0;
                for (int limbRow = 90; limbRow <= 99; ++limbRow) {
                    const auto limbStrip = measureSurfacePatchColor(*lowOrbitAntiSolarLimbFrame, 140, limbRow, 40, 1);
                    lowOrbitLimbPeakBlue = std::max(lowOrbitLimbPeakBlue, limbStrip.meanBlue);
                    if (limbStrip.meanBlue > 20.0) {
                        lowOrbitLimbMaximumRedOverBlue =
                            std::max(lowOrbitLimbMaximumRedOverBlue, limbStrip.meanRed / limbStrip.meanBlue);
                    }
                }
                const auto lowOrbitHorizonRow98 = measureSurfacePatchColor(*lowOrbitAntiSolarLimbFrame, 140, 98, 40, 1);
                const auto lowOrbitHorizonRow99 = measureSurfacePatchColor(*lowOrbitAntiSolarLimbFrame, 140, 99, 40, 1);
                const auto lowOrbitHorizonRow100 =
                    measureSurfacePatchColor(*lowOrbitAntiSolarLimbFrame, 140, 100, 40, 1);
                const double lowOrbitHorizonStepJump =
                    std::abs(lowOrbitHorizonRow100.meanLuminance - lowOrbitHorizonRow99.meanLuminance);
                const auto fourteenKilometerAboveHorizon =
                    measureSurfacePatchColor(*fourteenKilometerLimbFrame, 140, 99, 40, 1);
                const auto fourteenKilometerBelowHorizon =
                    measureSurfacePatchColor(*fourteenKilometerLimbFrame, 140, 100, 40, 1);
                const double fourteenKilometerHorizonJump = std::max(
                    {std::abs(fourteenKilometerBelowHorizon.meanRed - fourteenKilometerAboveHorizon.meanRed),
                     std::abs(fourteenKilometerBelowHorizon.meanGreen - fourteenKilometerAboveHorizon.meanGreen),
                     std::abs(fourteenKilometerBelowHorizon.meanBlue - fourteenKilometerAboveHorizon.meanBlue)});
                const auto climbBelowFifteenPatch = measureSurfacePatchColor(*climbBelowFifteenFrame, 140, 96, 40, 4);
                const auto climbAboveFifteenPatch = measureSurfacePatchColor(*climbAboveFifteenFrame, 140, 96, 40, 4);
                const double climbFifteenKilometerDelta =
                    std::max({std::abs(climbAboveFifteenPatch.meanRed - climbBelowFifteenPatch.meanRed),
                              std::abs(climbAboveFifteenPatch.meanGreen - climbBelowFifteenPatch.meanGreen),
                              std::abs(climbAboveFifteenPatch.meanBlue - climbBelowFifteenPatch.meanBlue)});
                const double opaqueSunCoreLuminance =
                    measureSurfacePatchColor(*opaqueOvercastSunFrame, 159, 99, 3, 3).meanLuminance;
                const double opaqueSunRingLuminance =
                    0.25 * (measureSurfacePatchColor(*opaqueOvercastSunFrame, 155, 99, 3, 3).meanLuminance +
                            measureSurfacePatchColor(*opaqueOvercastSunFrame, 163, 99, 3, 3).meanLuminance +
                            measureSurfacePatchColor(*opaqueOvercastSunFrame, 159, 95, 3, 3).meanLuminance +
                            measureSurfacePatchColor(*opaqueOvercastSunFrame, 159, 103, 3, 3).meanLuminance);
                const double opaqueSunDiscGhostExcess = opaqueSunCoreLuminance - opaqueSunRingLuminance;
                const auto cloudTopBelowPatch = measureSurfacePatchColor(*cloudTopBelowFrame, 80, 88, 160, 24);
                const auto cloudTopAbovePatch = measureSurfacePatchColor(*cloudTopAboveFrame, 80, 88, 160, 24);
                const double elevatedSecondSpanStepExcess = measureHorizontalStepExcess(*elevatedSecondSpanOnsetFrame);
                double cloudInnerActiveSignalDelta = 0.0;
                double cloudInnerPerColumnMaximumDelta = 0.0;
                for (int columnX = 144; columnX < 176; ++columnX) {
                    const auto clearPixel = measureSurfacePatchColor(*cloudInnerClearFrame, columnX, 100, 1, 1);
                    const auto abovePixel = measureSurfacePatchColor(*cloudInnerAboveFrame, columnX, 100, 1, 1);
                    const auto belowPixel = measureSurfacePatchColor(*cloudInnerBelowFrame, columnX, 100, 1, 1);
                    cloudInnerActiveSignalDelta =
                        std::max({cloudInnerActiveSignalDelta, std::abs(abovePixel.meanRed - clearPixel.meanRed),
                                  std::abs(abovePixel.meanGreen - clearPixel.meanGreen),
                                  std::abs(abovePixel.meanBlue - clearPixel.meanBlue)});
                    cloudInnerPerColumnMaximumDelta =
                        std::max({cloudInnerPerColumnMaximumDelta, std::abs(belowPixel.meanRed - abovePixel.meanRed),
                                  std::abs(belowPixel.meanGreen - abovePixel.meanGreen),
                                  std::abs(belowPixel.meanBlue - abovePixel.meanBlue)});
                }

                std::printf("[atmosphere-optics] sky3D vacuum=(%.1f,%.1f,%.1f L=%.1f) "
                            "modernN2=(%.1f,%.1f,%.1f L=%.1f) eclipseN2=(L=%.1f) "
                            "pureCO2=(%.1f,%.1f,%.1f L=%.1f horL=%.1f zenL=%.1f) hadeanSteam=(%.1f,%.1f,%.1f L=%.1f) "
                            "magma2405KDay=(%.1f,%.1f,%.1f L=%.1f) magma2405KNight=(%.1f,%.1f,%.1f L=%.1f) "
                            "silicate4000K=(%.1f,%.1f,%.1f L=%.1f)\n",
                            vacuumPatch.meanRed, vacuumPatch.meanGreen, vacuumPatch.meanBlue, vacuumPatch.meanLuminance,
                            modernPatch.meanRed, modernPatch.meanGreen, modernPatch.meanBlue, modernPatch.meanLuminance,
                            eclipsedPatch.meanLuminance, pureCarbonDioxidePatch.meanRed,
                            pureCarbonDioxidePatch.meanGreen, pureCarbonDioxidePatch.meanBlue,
                            pureCarbonDioxidePatch.meanLuminance, pureCarbonDioxideHorizonPatch.meanLuminance,
                            pureCarbonDioxideZenithPatch.meanLuminance, hadeanPatch.meanRed, hadeanPatch.meanGreen,
                            hadeanPatch.meanBlue, hadeanPatch.meanLuminance, magmaDayPatch.meanRed,
                            magmaDayPatch.meanGreen, magmaDayPatch.meanBlue, magmaDayPatch.meanLuminance,
                            magmaNightPatch.meanRed, magmaNightPatch.meanGreen, magmaNightPatch.meanBlue,
                            magmaNightPatch.meanLuminance, silicatePatch.meanRed, silicatePatch.meanGreen,
                            silicatePatch.meanBlue, silicatePatch.meanLuminance);
                std::printf("[atmosphere-optics] limb vacuum=(%.1f,%.1f,%.1f L=%.1f spaceL=%.1f) "
                            "modernN2=(%.1f,%.1f,%.1f L=%.1f) hadeanSteam=(%.1f,%.1f,%.1f L=%.1f)\n",
                            vacuumLimb.meanRed, vacuumLimb.meanGreen, vacuumLimb.meanBlue, vacuumLimb.meanLuminance,
                            vacuumSpace.meanLuminance, modernLimb.meanRed, modernLimb.meanGreen, modernLimb.meanBlue,
                            modernLimb.meanLuminance, hadeanLimb.meanRed, hadeanLimb.meanGreen, hadeanLimb.meanBlue,
                            hadeanLimb.meanLuminance);
                std::printf("[atmosphere-optics] orbital-attenuation vacuumSubsolarL=%.1f pureCO2SubsolarL=%.1f "
                            "flatUmbraL=%.1f backSlopeUmbraL=%.1f | disc modernDarkL=%.1f modernBrightL=%.1f "
                            "hadeanDiscL=%.1f alt115kmL=%.1f hadean110kmL=%.1f hadean120kmL=%.1f "
                            "hadeanHorSkyL=%.1f hadeanHorTer=(R=%.1f B=%.1f L=%.1f) flightHor=(above=%.1f below=%.1f) "
                            "| eclipse-boundary terrainVacL=%.1f "
                            "fullUmbraL=%.1f sunlitPathL=%.1f (R=%.1f B=%.1f)\n",
                            vacuumSubsolar.meanLuminance, pureCarbonDioxideSubsolar.meanLuminance,
                            flatUmbraPatch.meanLuminance, backSlopeUmbraPatch.meanLuminance,
                            modernDarkDisc.meanLuminance, modernBrightDisc.meanLuminance, hadeanDisc.meanLuminance,
                            highAltitudeTerrainPatch.meanLuminance, hadeanBelowTopPatch.meanLuminance,
                            hadeanAboveTopPatch.meanLuminance, hadeanHorizonSkyPatch.meanLuminance,
                            hadeanHorizonTerrainPatch.meanRed, hadeanHorizonTerrainPatch.meanBlue,
                            hadeanHorizonTerrainPatch.meanLuminance, hadeanFlightAboveZeroPatch.meanLuminance,
                            hadeanFlightBelowZeroPatch.meanLuminance, boundaryVacuumPatch.meanLuminance,
                            fullUmbraModernPatch.meanLuminance, boundaryModernPatch.meanLuminance,
                            boundaryModernPatch.meanRed, boundaryModernPatch.meanBlue);
                std::printf(
                    "[atmosphere-optics] sunset-optics terrain=(R=%.1f G=%.1f B=%.1f) "
                    "horGlow=(R=%.1f B=%.1f) upperSky=(R=%.1f B=%.1f) "
                    "pitchZeroRows=(%.1f,%.1f,%.1f,%.1f stepExcess=%.2f) "
                    "cloudEdgeHalo=(clear=%.2f faint=%.2f) hadeanSunsetMist=(R=%.1f B=%.1f) "
                    "cervanky=(clearR=%.1f cirrusR=%.1f cirrusG=%.1f cirrusB=%.1f) "
                    "cloudTangent=(%.1f,%.1f,%.1f,%.1f excess=%.2f) termDelta=%.2f "
                    "cirrusCross=(belowR=%.1f aboveR=%.1f) cirrusTan=(out=%.2f inSig=%.1f inColMaxRgbDelta=%.2f) "
                    "dualOrder=%.2f cloudBaseCross=(belowR=%.1f aboveR=%.1f) hadeanPitchZero=(%.1f,%.1f,%.1f,%.1f "
                    "excess=%.2f) halo=(px=%d active=%d) horCloud=(px=%d hf=%.3f vSlice=%.3f) "
                    "stars=(vac=%d ecl=%d day=%d opaqueNight=%d) opaqueSunGhost=%.2f "
                    "cloudTopCross=(belowL=%.1f aboveL=%.1f) secondSpanOnset=%.2f "
                    "cloudInnerTan=(inSig=%.1f inColMaxRgbDelta=%.2f) "
                    "lowOrbitLimb=(peakB=%.1f maxR/B=%.2f horRows=%.1f,%.1f,%.1f jump=%.1f hor14kmJump=%.1f "
                    "climb15kmDelta=%.1f discStars=%d) "
                    "cumulus3D=(std=%.1f spikes=%d moonlessL=%.2f moonlit=(R=%.2f,B=%.2f,L=%.2f) eclipsedMoonL=%.2f "
                    "moonEclipseMode=%.1f/%.1f) "
                    "skyGpu1440=(clear=%.3fms modern=%.3fms hadean=%.3fms) zeroDiscL=%.1f "
                    "mountainHorizon=(sky98=%.1f sky99=%.1f ter101=%.1f ter102=%.1f clearSky99=%.1f clearTer101=%.1f "
                    "maxColSeam=%.2f cloudAct=%.2f valleyCloudSig=%.2f valleyCloudL=%.1f valleyClearL=%.1f) "
                    "dualCrossingChecks=(sunCore=%.1f sunRing=%.1f sunGhost=%.2f taperSig=%.1f taperMaxDelta=%.2f "
                    "zeroCrossMaxDelta=%.2f zeroCrossAct=%.2f cirrusHor=(sky=%.1f clrSky=%.1f ter=%.1f clrTer=%.1f "
                    "ratio=%.3f)) "
                    "cpuSunT=(%.4f,%.4f,%.4f) dense56Bar=(magmaTer=(%.1f,%.1f,%.1f hue=%.3f) "
                    "co2Ter=(%.1f,%.1f,%.1f hue=%.3f)) antiTiling=(std=%.2f corr30km=%.3f corr37km=%.3f) "
                    "halfRes640=(mtnSeam=%.2f mtnAct=%.1f pitchExcess=%.2f sunGhost=%.2f dualGhost=%.2f)\n",
                    sunsetTerrainPatch.meanRed, sunsetTerrainPatch.meanGreen, sunsetTerrainPatch.meanBlue,
                    sunsetHorizonGlow.meanRed, sunsetHorizonGlow.meanBlue, sunsetUpperSkyPatch.meanRed,
                    sunsetUpperSkyPatch.meanBlue, sunsetRow98.meanLuminance, sunsetRow99.meanLuminance,
                    sunsetRow100.meanLuminance, sunsetRow101.meanLuminance, sunsetPitchZeroStepExcess,
                    sunsetClearSkyPatch.meanLuminance, sunsetFaintCloudPatch.meanLuminance,
                    hadeanSunsetMistPatch.meanRed, hadeanSunsetMistPatch.meanBlue, cervankyClearPatch.meanRed,
                    cervankyCirrusPatch.meanRed, cervankyCirrusPatch.meanGreen, cervankyCirrusPatch.meanBlue,
                    tangentRow98.meanLuminance, tangentRow99.meanLuminance, tangentRow100.meanLuminance,
                    tangentRow101.meanLuminance, cloudBaseTangentStepExcess, terminatorMaximumChannelDelta,
                    cirrusBelowPatch.meanRed, cirrusAbovePatch.meanRed, cirrusOuterTangentStepExcess,
                    cirrusInnerActiveSignalDelta, cirrusInnerPerColumnMaximumDelta, dualOrderStepExcess,
                    cloudBaseBelowPatch.meanRed, cloudBaseAbovePatch.meanRed, hadeanPitchRow98.meanLuminance,
                    hadeanPitchRow99.meanLuminance, hadeanPitchRow100.meanLuminance, hadeanPitchRow101.meanLuminance,
                    hadeanPitchZeroStepExcess, detachedHaloPixelCount, sparseCloudActivePixels,
                    horizonCloudActivePixels, horizonCloudMeanHighFrequency, horizonCloudVerticalSlicing,
                    vacuumStarSpikeCount, eclipseStarSpikeCount, daytimeModernStarSpikeCount,
                    opaqueOvercastNightStarSpikeCount, opaqueSunDiscGhostExcess, cloudTopBelowPatch.meanLuminance,
                    cloudTopAbovePatch.meanLuminance, elevatedSecondSpanStepExcess, cloudInnerActiveSignalDelta,
                    cloudInnerPerColumnMaximumDelta, lowOrbitLimbPeakBlue, lowOrbitLimbMaximumRedOverBlue,
                    lowOrbitHorizonRow98.meanLuminance, lowOrbitHorizonRow99.meanLuminance,
                    lowOrbitHorizonRow100.meanLuminance, lowOrbitHorizonStepJump, fourteenKilometerHorizonJump,
                    climbFifteenKilometerDelta, lowOrbitSolidDiscStarSpikeCount, overheadCumulusStandardDeviation,
                    overheadCumulusStarSpikeCount, moonlessNightCloudsPatch.meanLuminance,
                    moonlitNightCloudsPatch.meanRed, moonlitNightCloudsPatch.meanBlue,
                    moonlitNightCloudsPatch.meanLuminance, eclipsedMoonNightCloudsPatch.meanLuminance,
                    static_cast<double>(moonlitNightLayout.solarDiscAndEclipseModes.z),
                    static_cast<double>(nightSunLayout.solarDiscAndEclipseModes.z), clearSkyMillisecondsPerFrame,
                    modernCloudySkyMillisecondsPerFrame, hadeanCloudySkyMillisecondsPerFrame,
                    zeroDiscPatch.meanLuminance, mountainHorizonSkyRow98.meanLuminance,
                    mountainHorizonSkyRow99.meanLuminance, mountainHorizonTerrainRow101.meanLuminance,
                    mountainHorizonTerrainRow102.meanLuminance, mountainHorizonClearSkyRow99.meanLuminance,
                    mountainHorizonClearTerrainRow101.meanLuminance, mountainHorizonMaximumColumnSeamDelta,
                    mountainHorizonActiveCloudDelta, mountainValleyTerrainCloudSignal,
                    mountainValleyCloudyPatch.meanLuminance, mountainValleyClearPatch.meanLuminance,
                    dualCrossingSunCoreLuminance, dualCrossingSunRingLuminance, dualCrossingSunDiscGhostExcess,
                    dualCrossingTaperActiveSignalDelta, dualCrossingTaperPerColumnMaximumDelta,
                    cloudDeckGrazingZeroCrossingMaximumDelta, cloudDeckGrazingActiveCloudDelta,
                    cirrusHorizonSkyRow99.meanLuminance, cirrusHorizonClearSkyRow99.meanLuminance,
                    cirrusHorizonTerrainRow101.meanLuminance, cirrusHorizonClearTerrainRow101.meanLuminance,
                    cirrusHorizonTerrainToSkyRatio, cpuSunsetTransmittance.x, cpuSunsetTransmittance.y,
                    cpuSunsetTransmittance.z, magmaMidDistanceTerrainPatch.meanRed,
                    magmaMidDistanceTerrainPatch.meanGreen, magmaMidDistanceTerrainPatch.meanBlue,
                    (magmaMidDistanceTerrainPatch.meanGreen - magmaMidDistanceTerrainPatch.meanBlue) /
                        std::max(magmaMidDistanceTerrainPatch.meanRed - magmaMidDistanceTerrainPatch.meanBlue, 1.0),
                    carbonDioxideMidDistanceTerrainPatch.meanRed, carbonDioxideMidDistanceTerrainPatch.meanGreen,
                    carbonDioxideMidDistanceTerrainPatch.meanBlue,
                    (carbonDioxideMidDistanceTerrainPatch.meanGreen - carbonDioxideMidDistanceTerrainPatch.meanBlue) /
                        std::max(carbonDioxideMidDistanceTerrainPatch.meanRed -
                                     carbonDioxideMidDistanceTerrainPatch.meanBlue,
                                 1.0),
                    antiTilingStandardDeviation, antiTilingPeakThirtyKilometerCorrelation,
                    antiTilingPeakThirtySevenKilometerCorrelation, halfResolutionMountainMaxColumnSeam,
                    halfResolutionMountainActiveCloudDelta, halfResolutionPitchZeroStepExcess,
                    halfResolutionOpaqueSunGhost, halfResolutionDualCrossingGhost);

                const auto isZeroThermalRadiance =
                    [](const render::world::AtmosphericOpticalUniforms& optics) noexcept {
                        return optics.lowerBoundaryThermalRadianceAndFogExtinction.x == 0.0f &&
                               optics.lowerBoundaryThermalRadianceAndFogExtinction.y == 0.0f &&
                               optics.lowerBoundaryThermalRadianceAndFogExtinction.z == 0.0f;
                    };
                const bool coldWorldsZeroThermalRadiance =
                    isZeroThermalRadiance(vacuumOptics) && isZeroThermalRadiance(modernOptics) &&
                    isZeroThermalRadiance(pureCarbonDioxideOptics) && isZeroThermalRadiance(hadeanOptics);
                const bool vacuumExactDark = vacuumOptics.rayleighOpticalDepthAndMieAsymmetry.x == 0.0f &&
                                             vacuumOptics.mieOpticalDepthAndMultiScatterWeight.w == 0.0f &&
                                             vacuumOptics.lowerBoundaryThermalRadianceAndFogExtinction.w == 0.0f &&
                                             vacuumOptics.cloudDeckAltitudeCoverageAndExtinction.z == 0.0f &&
                                             vacuumPatch.meanLuminance < 4.0 &&
                                             std::abs(vacuumLimb.meanLuminance - vacuumSpace.meanLuminance) < 4.0;
                const bool modernBlueSky =
                    modernPatch.meanLuminance > 40.0 && modernPatch.meanBlue > modernPatch.meanRed * 1.25;
                // Sample-level lunar eclipse occlusion darkens daytime sky strongly during totality.
                const bool eclipseDarkensDaytimeSky = eclipsedPatch.meanLuminance < modernPatch.meanLuminance * 0.20;
                // Particle-free pure CO2 has zero fabricated Mie aerosols, zero fabricated UV absorption, zero clouds
                // or ground fog, true Beer-Lambert direct transmittance (<< 0.24), true two-stream Chandrasekhar /
                // Eddington Rayleigh transmission T(lambda) ~ 1 / (1 + 0.75 * tau) (linear R/B ~ 4.6 at 55 bar -> warm
                // golden-amber sky without fabricated aerosols), and a monotonic Eddington zenith-to-horizon gradient.
                const bool particleFreeCarbonDioxideHonest =
                    pureCarbonDioxideOptics.mieOpticalDepthAndMultiScatterWeight.x == 0.0f &&
                    pureCarbonDioxideOptics.mieOpticalDepthAndMultiScatterWeight.y == 0.0f &&
                    pureCarbonDioxideOptics.mieOpticalDepthAndMultiScatterWeight.z == 0.0f &&
                    pureCarbonDioxideOptics.absorptionOpticalDepthAndSkyIrradianceBoost.x == 0.0f &&
                    pureCarbonDioxideOptics.absorptionOpticalDepthAndSkyIrradianceBoost.y == 0.0f &&
                    pureCarbonDioxideOptics.absorptionOpticalDepthAndSkyIrradianceBoost.z == 0.0f &&
                    pureCarbonDioxideOptics.lowerBoundaryThermalRadianceAndFogExtinction.w == 0.0f &&
                    pureCarbonDioxideOptics.cloudDeckAltitudeCoverageAndExtinction.z == 0.0f &&
                    pureCarbonDioxideOptics.multiScatterTintAndSurfaceSunTransmittance.w < 0.01f &&
                    pureCarbonDioxidePatch.meanLuminance > 40.0 &&
                    pureCarbonDioxideZenithPatch.meanLuminance > pureCarbonDioxideHorizonPatch.meanLuminance * 1.15 &&
                    pureCarbonDioxidePatch.meanRed > pureCarbonDioxidePatch.meanBlue * 1.40 &&
                    pureCarbonDioxidePatch.meanRed < pureCarbonDioxidePatch.meanBlue * 3.50;
                const bool hadeanLuminousThickSky = hadeanPatch.meanLuminance > 60.0 &&
                                                    hadeanOptics.cloudDeckAltitudeCoverageAndExtinction.z > 0.30f &&
                                                    hadeanOptics.lowerBoundaryThermalRadianceAndFogExtinction.w > 0.0f;
                const bool magmaOceanWarmUnderglow =
                    magmaDayPatch.meanLuminance > 20.0 && magmaDayPatch.meanRed > magmaDayPatch.meanBlue * 1.40 &&
                    magmaNightPatch.meanLuminance > 20.0 && magmaNightPatch.meanRed > magmaNightPatch.meanBlue * 1.40;
                const bool silicateWarmCondensateSky =
                    silicatePatch.meanLuminance > 40.0 && silicatePatch.meanRed > silicatePatch.meanBlue * 1.20 &&
                    silicateOptics.cloudDeckAltitudeCoverageAndExtinction.z > 0.30f &&
                    silicateOptics.lowerBoundaryThermalRadianceAndFogExtinction.w > 0.0f;
                // Exact 1/(4*pi)-normalized Rayleigh scattering with E_sun = 1.15*pi produces a crisp sapphire 1-bar
                // orbital limb (+20 blue above the galactic-plane vacuum background, B > 1.30 * R) without 4*pi
                // single-scatter over-brightening; conservative Meador & Weaver (1980) two-stream transfer keeps
                // dense 65 bar Hadean horizon terrain physically attenuated (L ~ 32, R/B > 3.5) without fake boost.
                const bool orbitalLimbVisible = modernLimb.meanLuminance > vacuumLimb.meanLuminance + 8.0 &&
                                                modernLimb.meanBlue > vacuumLimb.meanBlue + 18.0 &&
                                                modernLimb.meanBlue > modernLimb.meanRed * 1.30 &&
                                                hadeanLimb.meanLuminance > vacuumLimb.meanLuminance + 60.0;
                const bool orbitalDiscAndHighAltitudeFogClean =
                    modernBrightDisc.meanLuminance > modernDarkDisc.meanLuminance + 25.0 &&
                    hadeanDisc.meanLuminance > 60.0 && highAltitudeTerrainPatch.meanLuminance > 40.0 &&
                    hadeanBelowTopPatch.meanLuminance > 40.0 && hadeanAboveTopPatch.meanLuminance > 40.0 &&
                    std::abs(hadeanAboveTopPatch.meanLuminance - hadeanBelowTopPatch.meanLuminance) < 8.0 &&
                    hadeanHorizonTerrainPatch.meanLuminance > 28.0 &&
                    std::abs(hadeanHorizonTerrainPatch.meanLuminance - hadeanHorizonSkyPatch.meanLuminance) < 25.0 &&
                    hadeanHorizonTerrainPatch.meanRed > hadeanHorizonTerrainPatch.meanBlue * 3.5 &&
                    std::abs(hadeanFlightBelowZeroPatch.meanLuminance - hadeanFlightAboveZeroPatch.meanLuminance) <
                        12.0;
                const bool orbitalSolarPathAttenuated =
                    vacuumSubsolar.meanLuminance > pureCarbonDioxideSubsolar.meanLuminance + 15.0 &&
                    pureCarbonDioxideSubsolar.meanLuminance > 40.0;
                const bool backSlopeUmbraDark =
                    flatUmbraPatch.meanLuminance < pureCarbonDioxideSubsolar.meanLuminance * 0.35 &&
                    backSlopeUmbraPatch.meanLuminance < pureCarbonDioxideSubsolar.meanLuminance * 0.35 &&
                    std::abs(backSlopeUmbraPatch.meanLuminance - flatUmbraPatch.meanLuminance) < 1.0;
                const bool shadowBoundaryAerialPerspectiveLit =
                    boundaryVacuumPatch.meanLuminance < 12.0 && fullUmbraModernPatch.meanLuminance < 12.0 &&
                    boundaryModernPatch.meanLuminance > fullUmbraModernPatch.meanLuminance + 20.0 &&
                    boundaryModernPatch.meanBlue > boundaryModernPatch.meanRed * 1.20;
                const bool sunsetTerrainAndSkyStratified =
                    sunsetTerrainPatch.meanLuminance > 15.0 &&
                    sunsetTerrainPatch.meanRed > sunsetTerrainPatch.meanBlue * 1.40 &&
                    sunsetHorizonGlow.meanRed > sunsetHorizonGlow.meanBlue * 1.35 &&
                    (sunsetUpperSkyPatch.meanBlue / std::max(sunsetUpperSkyPatch.meanRed, 1.0)) >
                        (sunsetHorizonGlow.meanBlue / std::max(sunsetHorizonGlow.meanRed, 1.0)) * 1.25 &&
                    sunsetPitchZeroStepExcess < 2.5;
                const bool cloudEdgeZeroHaloAndMistHarmony =
                    std::abs(sunsetFaintCloudPatch.meanLuminance - sunsetClearSkyPatch.meanLuminance) < 2.0 &&
                    hadeanSunsetMistPatch.meanRed > hadeanSunsetMistPatch.meanBlue * 4.0 &&
                    hadeanSunsetMistPatch.meanRed > hadeanSunsetMistPatch.meanGreen &&
                    hadeanPitchRow98.meanLuminance >= hadeanPitchRow99.meanLuminance - 0.35 &&
                    hadeanPitchRow99.meanLuminance >= hadeanPitchRow100.meanLuminance - 0.35 &&
                    hadeanPitchRow100.meanLuminance >= hadeanPitchRow101.meanLuminance - 0.35 &&
                    hadeanPitchZeroStepExcess < 0.25 && sparseCloudActivePixels >= 200 && detachedHaloPixelCount < 30 &&
                    horizonCloudActivePixels >= 200 && horizonCloudMeanHighFrequency < 1.20 &&
                    horizonCloudVerticalSlicing < 1.20 && vacuumStarSpikeCount >= 5 && eclipseStarSpikeCount >= 5 &&
                    daytimeModernStarSpikeCount == 0 && opaqueOvercastNightStarSpikeCount == 0 &&
                    opaqueSunDiscGhostExcess < 1.5 &&
                    std::abs(cloudTopAbovePatch.meanLuminance - cloudTopBelowPatch.meanLuminance) < 3.0 &&
                    elevatedSecondSpanStepExcess < 2.5 && cloudInnerActiveSignalDelta >= 5.0 &&
                    cloudInnerPerColumnMaximumDelta < 3.5 && lowOrbitLimbPeakBlue > 78.0 &&
                    lowOrbitLimbMaximumRedOverBlue < 0.92 && lowOrbitHorizonStepJump < 16.0 &&
                    fourteenKilometerHorizonJump < 16.0 && climbFifteenKilometerDelta < 4.0 &&
                    lowOrbitSolidDiscStarSpikeCount == 0 && overheadCumulusStandardDeviation >= 6.0 &&
                    overheadCumulusStarSpikeCount == 0 && moonlitNightLayout.solarDiscAndEclipseModes.z == 0.0f &&
                    nightSunLayout.solarDiscAndEclipseModes.z > 0.5f &&
                    moonlitNightCloudsPatch.meanLuminance > moonlessNightCloudsPatch.meanLuminance + 3.0 &&
                    moonlitNightCloudsPatch.meanBlue > moonlessNightCloudsPatch.meanBlue + 2.5 &&
                    moonlitNightCloudsPatch.meanLuminance > eclipsedMoonNightCloudsPatch.meanLuminance + 2.0 &&
                    moonlitNightCloudsPatch.meanLuminance < 35.0 && modernCloudySkyMillisecondsPerFrame < 4.5 &&
                    hadeanCloudySkyMillisecondsPerFrame < 4.5 &&
                    vacuumOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z == 0.0f &&
                    pureCarbonDioxideOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z == 0.0f &&
                    hadeanOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z == 0.0f &&
                    modernOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z > 0.25f &&
                    cervankyCirrusPatch.meanRed > cervankyClearPatch.meanRed + 4.0 &&
                    cervankyCirrusPatch.meanRed > cervankyCirrusPatch.meanBlue * 1.20 &&
                    cloudBaseTangentStepExcess < 2.5 && terminatorMaximumChannelDelta < 3.0 &&
                    std::abs(cirrusAbovePatch.meanRed - cirrusBelowPatch.meanRed) < 6.0 &&
                    cirrusOuterTangentStepExcess < 2.5 && cirrusInnerActiveSignalDelta >= 3.5 &&
                    cirrusInnerPerColumnMaximumDelta < 3.5 && dualOrderStepExcess < 4.0 &&
                    std::abs(cloudBaseAbovePatch.meanRed - cloudBaseBelowPatch.meanRed) < 6.0 &&
                    zeroDiscPatch.meanLuminance > 40.0 && zeroDiscPatch.meanBlue > zeroDiscPatch.meanRed * 1.20 &&
                    cpuSunsetTransmittance.x > 0.02f && cpuSunsetTransmittance.x > cpuSunsetTransmittance.z * 3.0f &&
                    cpuVacuumTransmittance.x == 1.0f && cpuVacuumTransmittance.y == 1.0f &&
                    cpuVacuumTransmittance.z == 1.0f && cpuDegenerateSunTransmittance.x == 1.0f &&
                    cpuDegenerateSunTransmittance.y == 1.0f && cpuDegenerateSunTransmittance.z == 1.0f;

                // HSV hue ratio (G - B) / (R - B) is exposure-invariant for warm hues (R > G > B):
                // pure golden-amber sits at 0.50-0.58 (30-35 deg), whereas the aliased 3-channel (680/550/440 nm)
                // olive-green artifact jumped to 0.65-0.71 (39-43 deg) on 2405 K magma and > 1.0 (teal) on sunlit CO2.
                const double magmaMidDistanceHueRatio =
                    (magmaMidDistanceTerrainPatch.meanGreen - magmaMidDistanceTerrainPatch.meanBlue) /
                    std::max(magmaMidDistanceTerrainPatch.meanRed - magmaMidDistanceTerrainPatch.meanBlue, 1.0);
                const double carbonDioxideMidDistanceHueRatio =
                    (carbonDioxideMidDistanceTerrainPatch.meanGreen - carbonDioxideMidDistanceTerrainPatch.meanBlue) /
                    std::max(carbonDioxideMidDistanceTerrainPatch.meanRed -
                                 carbonDioxideMidDistanceTerrainPatch.meanBlue,
                             1.0);
                const bool spectralDenseAtmosphereRegressionClean =
                    magmaMidDistanceTerrainPatch.meanRed > 30.0 &&
                    magmaMidDistanceTerrainPatch.meanRed > magmaMidDistanceTerrainPatch.meanGreen &&
                    magmaMidDistanceTerrainPatch.meanGreen > magmaMidDistanceTerrainPatch.meanBlue &&
                    magmaMidDistanceHueRatio < 0.60 && carbonDioxideMidDistanceTerrainPatch.meanRed > 30.0 &&
                    carbonDioxideMidDistanceTerrainPatch.meanRed > carbonDioxideMidDistanceTerrainPatch.meanGreen &&
                    carbonDioxideMidDistanceTerrainPatch.meanGreen > carbonDioxideMidDistanceTerrainPatch.meanBlue &&
                    carbonDioxideMidDistanceHueRatio < 0.62 &&
                    std::abs(cpuVacuumSpectralTransmittance.x - 1.0) < 1.0e-6 &&
                    std::abs(cpuVacuumSpectralTransmittance.y - 1.0) < 1.0e-6 &&
                    std::abs(cpuVacuumSpectralTransmittance.z - 1.0) < 1.0e-6 &&
                    cpuDenseCarbonDioxideTransmittance.x > cpuDenseCarbonDioxideTransmittance.y &&
                    cpuDenseCarbonDioxideTransmittance.y >= cpuDenseCarbonDioxideTransmittance.z &&
                    cpuDenseCarbonDioxideTransmittance.z >= 0.0 && planck2405Projected.x > 0.0 &&
                    planck2405Reference.x > 0.0f &&
                    std::abs((planck2405Projected.y / planck2405Projected.x) -
                             static_cast<double>(planck2405Reference.y / planck2405Reference.x)) < 0.02 &&
                    std::abs((planck2405Projected.z / planck2405Projected.x) -
                             static_cast<double>(planck2405Reference.z / planck2405Reference.x)) < 0.02 &&
                    std::abs(planck2405Projected.x - static_cast<double>(planck2405Reference.x)) <
                        static_cast<double>(planck2405Reference.x) * 0.02 &&
                    std::abs(planck1800Luminance - 1.78) < 0.02 && coldShortBands == glm::vec4{0.0f} &&
                    coldLongBands == glm::vec4{0.0f};

                const bool mountainHorizonCloudsSeamless =
                    mountainHorizonActiveCloudDelta >= 8.0 &&
                    std::abs(mountainHorizonTerrainRow101.meanLuminance - mountainHorizonSkyRow99.meanLuminance) <
                        3.5 &&
                    mountainHorizonMaximumColumnSeamDelta < 7.0 &&
                    mountainHorizonSkyRow99.meanLuminance >= mountainHorizonClearSkyRow99.meanLuminance - 12.0 &&
                    mountainValleyTerrainCloudSignal > 4.0 && dualCrossingSunDiscGhostExcess < 1.8 &&
                    dualCrossingTaperActiveSignalDelta >= 5.0 && dualCrossingTaperPerColumnMaximumDelta < 3.5 &&
                    cloudDeckGrazingActiveCloudDelta >= 8.0 && cloudDeckGrazingZeroCrossingMaximumDelta < 2.0 &&
                    cirrusHorizonSkySignalLuminance >= 8.0 && cirrusHorizonTerrainSignalLuminance >= 4.0 &&
                    cirrusHorizonTerrainToSkyRatio <= 0.96;

                const bool cloudAntiTilingDecorrelated = antiTilingStandardDeviation >= 6.0 &&
                                                         antiTilingPeakThirtyKilometerCorrelation < 0.35 &&
                                                         antiTilingPeakThirtySevenKilometerCorrelation < 0.35;
                const bool halfResolutionSkyUpsamplingClean =
                    halfResolutionMountainActiveCloudDelta >= 8.0 &&
                    std::abs(halfResolutionMountainTerrainRow202.meanLuminance -
                             halfResolutionMountainSkyRow198.meanLuminance) < 3.5 &&
                    halfResolutionMountainMaxColumnSeam < 7.0 && halfResolutionPitchZeroStepExcess < 2.5 &&
                    halfResolutionOpaqueSunGhost < 1.5 && halfResolutionDualCrossingGhost < 3.0;

                // Sub-viewport froxel UV alignment check: offset 240x150 viewport inside a 320x200 target must match
                // a full 240x150 render of golden-hour atmospheric terrain with zero froxel coordinate shift.
                const auto fullViewportSunsetFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                    headless, surfaceRenderer, skyTextures, sunsetTerrainExplorer, brightRelief, sunsetSunLayout,
                    modernEarthState, clearModernOptics, 240U, 150U);
                const auto offsetSubViewportSunsetFrame = renderSurfaceSkyWithAtmosphereAtResolution(
                    headless, surfaceRenderer, skyTextures, sunsetTerrainExplorer, brightRelief, sunsetSunLayout,
                    modernEarthState, clearModernOptics, 320U, 200U, SDL_Rect{40, 25, 240, 150});
                bool froxelSubViewportAligned = false;
                if (fullViewportSunsetFrame && offsetSubViewportSunsetFrame) {
                    const auto fullPatch = measureSurfacePatchColor(*fullViewportSunsetFrame, 80, 60, 80, 50);
                    const auto offsetPatch =
                        measureSurfacePatchColor(*offsetSubViewportSunsetFrame, 40 + 80, 25 + 60, 80, 50);
                    const double maximumChannelDelta = std::max({std::abs(offsetPatch.meanRed - fullPatch.meanRed),
                                                                 std::abs(offsetPatch.meanGreen - fullPatch.meanGreen),
                                                                 std::abs(offsetPatch.meanBlue - fullPatch.meanBlue)});
                    froxelSubViewportAligned = fullPatch.meanRed > 15.0 && maximumChannelDelta < 1.5;
                    std::printf("[atmosphere-optics] froxel-subviewport full=(%.1f,%.1f,%.1f) offset=(%.1f,%.1f,%.1f) "
                                "maxDelta=%.3f\n",
                                fullPatch.meanRed, fullPatch.meanGreen, fullPatch.meanBlue, offsetPatch.meanRed,
                                offsetPatch.meanGreen, offsetPatch.meanBlue, maximumChannelDelta);
                }

                const bool chappuisOzoneOpticsActive =
                    chappuisZero.x == 0.0f && chappuisZero.y == 0.0f && chappuisZero.z == 0.0f &&
                    std::abs(chappuisThreeHundred.x - 0.024f) < 1.0e-6f &&
                    std::abs(chappuisThreeHundred.y - 0.022f) < 1.0e-6f &&
                    std::abs(chappuisThreeHundred.z - 0.0014f) < 1.0e-6f &&
                    modernOptics.absorptionOpticalDepthAndSkyIrradianceBoost.x == 0.0f &&
                    modernOptics.absorptionOpticalDepthAndSkyIrradianceBoost.y == 0.0f &&
                    modernOptics.absorptionOpticalDepthAndSkyIrradianceBoost.z == 0.0f &&
                    std::abs(presentLevelOzoneState.ozoneColumnDobsonUnits - 300.0) < 1.0e-9 &&
                    std::abs(presentLevelOzoneOptics.absorptionOpticalDepthAndSkyIrradianceBoost.x - 0.024f) <
                        1.0e-4f &&
                    std::abs(presentLevelOzoneOptics.absorptionOpticalDepthAndSkyIrradianceBoost.y - 0.022f) <
                        1.0e-4f &&
                    std::abs(presentLevelOzoneOptics.absorptionOpticalDepthAndSkyIrradianceBoost.z - 0.0014f) <
                        1.0e-4f &&
                    presentLevelOzoneOptics.rayleighOpticalDepthAndMieAsymmetry.z > 0.0f &&
                    std::isfinite(chappuisExtremeDouble.x) && std::isfinite(chappuisExtremeDouble.y) &&
                    std::isfinite(chappuisExtremeDouble.z) &&
                    std::abs(chappuisExtremeDouble.x - chappuisMaximumClamp.x) < 1.0e-6f &&
                    std::abs(chappuisExtremeDouble.y - chappuisMaximumClamp.y) < 1.0e-6f &&
                    std::abs(chappuisExtremeDouble.z - chappuisMaximumClamp.z) < 1.0e-6f &&
                    presentLevelOzoneOptics.mieOpticalDepthAndMultiScatterWeight.w ==
                        ozoneFreeReferenceOptics.mieOpticalDepthAndMultiScatterWeight.w &&
                    presentLevelOzoneOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w ==
                        ozoneFreeReferenceOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w &&
                    presentLevelOzoneOptics.multiScatterTintAndSurfaceSunTransmittance.w <
                        ozoneFreeReferenceOptics.multiScatterTintAndSurfaceSunTransmittance.w;

                // Issue #715: 8-band [380, 740] nm D65 white identity, stratospheric Chappuis ozone slant integral,
                // and live GPU 1-bar Earth blue-hour (-2 deg solar elevation) ozone deepening check (300 DU vs 0 DU).
                const glm::dvec3 spectralD65Identity =
                    render::world::projectSpectralBandEightRadianceToRgb({glm::dvec4{1.0}, glm::dvec4{1.0}});
                const double ozoneZenithColumn = render::world::evaluateStratosphericOzoneSlantColumn(
                    0.0, 1.0, 6'371'000.0, 12.0 * 8400.0, 25'000.0, 15'000.0);
                const double ozoneHorizonColumn = render::world::evaluateStratosphericOzoneSlantColumn(
                    0.0, 0.0, 6'371'000.0, 12.0 * 8400.0, 25'000.0, 15'000.0);
                const double ozoneTwilightStratosphereColumn = render::world::evaluateStratosphericOzoneSlantColumn(
                    25'000.0, -0.01745, 6'371'000.0, 12.0 * 8400.0, 25'000.0, 15'000.0);
                auto earthOneBarOzoneState = buildSyntheticAtmosphereState(0.79, 0.0004, 0.0, 0.0, 288.0, 0.0);
                earthOneBarOzoneState.atmosphericOxygenMassKilograms =
                    earthReferenceOxygenPartialPressurePascals *
                    (earthReferenceSurfaceAreaSquareMeters / earthReferenceSurfaceGravityMetersPerSecondSquared);
                refreshDerivedAtmosphereState(earthOneBarOzoneState, earthReferenceSurfaceGravityMetersPerSecondSquared,
                                              earthReferenceSurfaceAreaSquareMeters, 288.0, 0.10);
                auto earthOneBarNoOzoneState = earthOneBarOzoneState;
                earthOneBarNoOzoneState.ozoneColumnDobsonUnits = 0.0;
                auto clearOzoneBlueHourOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                    earthOneBarOzoneState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
                clearOzoneBlueHourOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
                clearOzoneBlueHourOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
                auto clearNoOzoneBlueHourOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(
                    earthOneBarNoOzoneState, earthReferenceSurfaceGravityMetersPerSecondSquared, 288.0);
                clearNoOzoneBlueHourOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
                clearNoOzoneBlueHourOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;
                const auto blueHourSunLayout =
                    buildRealisticSpaceSkyLayoutWithSun(glm::normalize(glm::dvec3{0.99939, -0.03490, 0.0}), false);
                const auto blueHourZenithExplorer = makeTestSurfaceExplorer(true, 20.0, 0.0, 1.05);
                const auto blueHourWithOzoneFrame = renderSurfaceSkyWithAtmosphere(
                    headless, surfaceRenderer, skyTextures, blueHourZenithExplorer, relief, blueHourSunLayout,
                    earthOneBarOzoneState, clearOzoneBlueHourOptics);
                const auto blueHourWithoutOzoneFrame = renderSurfaceSkyWithAtmosphere(
                    headless, surfaceRenderer, skyTextures, blueHourZenithExplorer, relief, blueHourSunLayout,
                    earthOneBarNoOzoneState, clearNoOzoneBlueHourOptics);
                bool spectralEightBandBlueHourClean = false;
                if (blueHourWithOzoneFrame && blueHourWithoutOzoneFrame) {
                    const auto ozonePatch = measureSurfacePatchColor(*blueHourWithOzoneFrame, 100, 40, 120, 80);
                    const auto noOzonePatch = measureSurfacePatchColor(*blueHourWithoutOzoneFrame, 100, 40, 120, 80);
                    const double ozoneBlueOverRed = ozonePatch.meanBlue / std::max(ozonePatch.meanRed, 1.0);
                    const double noOzoneBlueOverRed = noOzonePatch.meanBlue / std::max(noOzonePatch.meanRed, 1.0);
                    spectralEightBandBlueHourClean =
                        std::abs(spectralD65Identity.x - 1.0) < 1.0e-5 &&
                        std::abs(spectralD65Identity.y - 1.0) < 1.0e-5 &&
                        std::abs(spectralD65Identity.z - 1.0) < 1.0e-5 && std::abs(ozoneZenithColumn - 1.0) < 1.0e-3 &&
                        ozoneHorizonColumn > 10.0 && ozoneTwilightStratosphereColumn > 25.0 &&
                        ozonePatch.meanBlue > 4.5 && ozoneBlueOverRed > 1.85 &&
                        ozoneBlueOverRed > noOzoneBlueOverRed * 1.20;
                    std::printf("[atmosphere-optics] spectral-8band-blue-hour d65=(%.6f,%.6f,%.6f) "
                                "ozoneCol=(zenith=%.4f hor=%.2f strat=%.2f) "
                                "blueHour300DU=(%.1f,%.1f,%.1f B/R=%.2f) blueHour0DU=(%.1f,%.1f,%.1f B/R=%.2f)\n",
                                spectralD65Identity.x, spectralD65Identity.y, spectralD65Identity.z, ozoneZenithColumn,
                                ozoneHorizonColumn, ozoneTwilightStratosphereColumn, ozonePatch.meanRed,
                                ozonePatch.meanGreen, ozonePatch.meanBlue, ozoneBlueOverRed, noOzonePatch.meanRed,
                                noOzonePatch.meanGreen, noOzonePatch.meanBlue, noOzoneBlueOverRed);
                }

                // Issue #738: Antisolar Belt of Venus & Earth's Shadow vertical profile (-0.8 deg solar elevation,
                // Moon placed at nadir below the ground and polar aurora suppressed to isolate pure atmospheric optics;
                // camera pitches +0.14 rad (+8.02 deg, 62 deg vertical FOV) over flat sea-level boundaryRelief so
                // rows 120..123 probe +0.6 deg Earth's Shadow, rows 105..113 probe +4.5 deg Belt of Venus, and
                // rows 52..64 probe +22 deg upper twilight blue sky).
                const auto antisolarTwilightSunLayout = buildRealisticSpaceSkyLayoutWithSun(
                    glm::normalize(glm::dvec3{0.99990, -0.01396, 0.0}), false, glm::dvec3{0.0, -384'400'000.0, 0.0});
                auto antisolarOzoneOptics = clearOzoneBlueHourOptics;
                antisolarOzoneOptics.stratosphericOzoneAndUpperAtmosphere.w = 0.0f;
                auto antisolarNoOzoneOptics = clearNoOzoneBlueHourOptics;
                antisolarNoOzoneOptics.stratosphericOzoneAndUpperAtmosphere.w = 0.0f;
                const auto antisolarHorizonExplorer =
                    makeTestSurfaceExplorer(true, 20.0, -0.5 * std::numbers::pi, 0.14);
                const auto antisolarOzoneFrame = renderSurfaceSkyWithAtmosphere(
                    headless, surfaceRenderer, skyTextures, antisolarHorizonExplorer, boundaryRelief,
                    antisolarTwilightSunLayout, earthOneBarOzoneState, antisolarOzoneOptics);
                const auto antisolarNoOzoneFrame = renderSurfaceSkyWithAtmosphere(
                    headless, surfaceRenderer, skyTextures, antisolarHorizonExplorer, boundaryRelief,
                    antisolarTwilightSunLayout, earthOneBarNoOzoneState, antisolarNoOzoneOptics);
                bool beltOfVenusAndEarthShadowClean = false;
                if (antisolarOzoneFrame && antisolarNoOzoneFrame) {
                    const auto shadowPatch = measureSurfacePatchColor(*antisolarOzoneFrame, 100, 120, 120, 3);
                    const auto beltPatch = measureSurfacePatchColor(*antisolarOzoneFrame, 100, 105, 120, 8);
                    const auto upperSkyPatch = measureSurfacePatchColor(*antisolarOzoneFrame, 100, 52, 120, 12);
                    const auto beltNoOzonePatch = measureSurfacePatchColor(*antisolarNoOzoneFrame, 100, 105, 120, 8);
                    const double shadowRedOverGreen = shadowPatch.meanRed / std::max(shadowPatch.meanGreen, 1.0);
                    const double beltRedOverGreen = beltPatch.meanRed / std::max(beltPatch.meanGreen, 1.0);
                    const double upperRedOverGreen = upperSkyPatch.meanRed / std::max(upperSkyPatch.meanGreen, 1.0);
                    const double beltBlueOverGreen = beltPatch.meanBlue / std::max(beltPatch.meanGreen, 1.0);
                    const double beltNoOzoneBlueOverGreen =
                        beltNoOzonePatch.meanBlue / std::max(beltNoOzonePatch.meanGreen, 1.0);
                    beltOfVenusAndEarthShadowClean = beltPatch.meanLuminance > shadowPatch.meanLuminance * 1.40 &&
                                                     shadowPatch.meanBlue > shadowPatch.meanRed * 1.25 &&
                                                     beltRedOverGreen > shadowRedOverGreen * 1.30 &&
                                                     beltRedOverGreen > upperRedOverGreen * 1.25 &&
                                                     beltBlueOverGreen > beltNoOzoneBlueOverGreen * 1.20;
                    std::printf("[atmosphere-optics] belt-of-venus-earth-shadow "
                                "shadow=(%.1f,%.1f,%.1f L=%.1f R/G=%.2f) "
                                "belt300DU=(%.1f,%.1f,%.1f L=%.1f R/G=%.2f B/G=%.2f) "
                                "belt0DU=(%.1f,%.1f,%.1f B/G=%.2f) upperSky=(%.1f,%.1f,%.1f R/G=%.2f) ok=%d\n",
                                shadowPatch.meanRed, shadowPatch.meanGreen, shadowPatch.meanBlue,
                                shadowPatch.meanLuminance, shadowRedOverGreen, beltPatch.meanRed, beltPatch.meanGreen,
                                beltPatch.meanBlue, beltPatch.meanLuminance, beltRedOverGreen, beltBlueOverGreen,
                                beltNoOzonePatch.meanRed, beltNoOzonePatch.meanGreen, beltNoOzonePatch.meanBlue,
                                beltNoOzoneBlueOverGreen, upperSkyPatch.meanRed, upperSkyPatch.meanGreen,
                                upperSkyPatch.meanBlue, upperRedOverGreen, beltOfVenusAndEarthShadowClean ? 1 : 0);
                }

                passed = coldWorldsZeroThermalRadiance && vacuumExactDark && modernBlueSky &&
                         eclipseDarkensDaytimeSky && particleFreeCarbonDioxideHonest && hadeanLuminousThickSky &&
                         magmaOceanWarmUnderglow && silicateWarmCondensateSky && orbitalLimbVisible &&
                         orbitalDiscAndHighAltitudeFogClean && orbitalSolarPathAttenuated && backSlopeUmbraDark &&
                         shadowBoundaryAerialPerspectiveLit && sunsetTerrainAndSkyStratified &&
                         cloudEdgeZeroHaloAndMistHarmony && spectralDenseAtmosphereRegressionClean &&
                         mountainHorizonCloudsSeamless && cloudAntiTilingDecorrelated &&
                         halfResolutionSkyUpsamplingClean && froxelSubViewportAligned && chappuisOzoneOpticsActive &&
                         spectralEightBandBlueHourClean && beltOfVenusAndEarthShadowClean;
            }
        }
        globeBuffers.release();
        skyTextures.release();
        surfaceRenderer.release();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test

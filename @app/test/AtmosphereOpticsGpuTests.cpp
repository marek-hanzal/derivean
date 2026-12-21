// Cohesive headless Metal GPU atmosphere-optics verification suite (~575 lines): validates vacuum invariance, modern
// 1 bar N2 blue Rayleigh sky/limb, particle-free CO2 optical control & Eddington zenith-to-horizon contrast, total
// solar eclipse sky darkening, shadow-boundary terrain aerial perspective, orbital/flat-map solar-path attenuation
// consistency, orbital solid-disc contrast & high-altitude fog stability, dense Hadean CO2/steam optically-thick
// sky/limb & volumetric clouds/fog, 2405 K magma-ocean day/night thermal underglow & floodlight-mode parity, and
// 4000 K silicate rock-vapor sky optics.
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
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <optional>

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
    const auto configuration = makeInitialOrbitConfiguration();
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

[[nodiscard]] PresentedFrame::Surface renderSurfaceSkyWithAtmosphere(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphereState,
    const render::world::AtmosphericOpticalUniforms& atmosphericOptics, bool daylightEnabled = true) {
    constexpr double planetRadiusMeters = 6'371'000.0;
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;

    engine::surfaceExplorer::SurfaceChunkStream stream{};
    engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = daylightEnabled;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = static_cast<float>(
        atmosphereState.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals);
    options.atmosphericScaleHeightMeters = static_cast<float>(atmosphereState.scaleHeightMeters);
    options.atmosphericOptics = atmosphericOptics;

    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    auto image =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                              planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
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

            const auto vacuumSky = renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer,
                                                                  relief, daySunLayout, vacuumState, vacuumOptics);
            const auto modernSky = renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer,
                                                                  relief, daySunLayout, modernEarthState, modernOptics);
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
            const auto magmaOceanFloodlightSky =
                renderSurfaceSkyWithAtmosphere(headless, surfaceRenderer, skyTextures, explorer, relief, daySunLayout,
                                               magmaOcean2405KelvinState, magmaOcean2405KelvinOptics, false);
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

            if (vacuumSky && modernSky && eclipsedModernSky && pureCarbonDioxideSky && pureCarbonDioxideHorizonSky &&
                pureCarbonDioxideZenithSky && hadeanSky && magmaOceanDaySky && magmaOceanNightSky &&
                magmaOceanFloodlightSky && silicateSky && highAltitudeModernTerrain && hadeanBelowTopTerrain &&
                hadeanAboveTopTerrain && hadeanHorizonFrame && hadeanFlightHorizonFrame && vacuumGlobe && modernGlobe &&
                modernBrightGlobe && hadeanGlobe && vacuumFlatSurface && pureCarbonDioxideFlatSurface &&
                flatUmbraSurface && backSlopeUmbraSurface && boundaryVacuumTerrain && boundaryModernTerrain &&
                fullUmbraModernTerrain) {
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
                const auto magmaFloodlightPatch = measureSurfacePatchColor(*magmaOceanFloodlightSky, 100, 40, 120, 80);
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
                std::printf(
                    "[atmosphere-optics] orbital-attenuation vacuumSubsolarL=%.1f pureCO2SubsolarL=%.1f "
                    "flatUmbraL=%.1f backSlopeUmbraL=%.1f | disc modernDarkL=%.1f modernBrightL=%.1f "
                    "hadeanDiscL=%.1f alt115kmL=%.1f hadean110kmL=%.1f hadean120kmL=%.1f "
                    "hadeanHorSkyL=%.1f hadeanHorTer=(R=%.1f B=%.1f L=%.1f) flightHor=(above=%.1f below=%.1f) "
                    "floodlight2405KL=%.1f | eclipse-boundary terrainVacL=%.1f "
                    "fullUmbraL=%.1f sunlitPathL=%.1f (R=%.1f B=%.1f)\n",
                    vacuumSubsolar.meanLuminance, pureCarbonDioxideSubsolar.meanLuminance, flatUmbraPatch.meanLuminance,
                    backSlopeUmbraPatch.meanLuminance, modernDarkDisc.meanLuminance, modernBrightDisc.meanLuminance,
                    hadeanDisc.meanLuminance, highAltitudeTerrainPatch.meanLuminance, hadeanBelowTopPatch.meanLuminance,
                    hadeanAboveTopPatch.meanLuminance, hadeanHorizonSkyPatch.meanLuminance,
                    hadeanHorizonTerrainPatch.meanRed, hadeanHorizonTerrainPatch.meanBlue,
                    hadeanHorizonTerrainPatch.meanLuminance, hadeanFlightAboveZeroPatch.meanLuminance,
                    hadeanFlightBelowZeroPatch.meanLuminance, magmaFloodlightPatch.meanLuminance,
                    boundaryVacuumPatch.meanLuminance, fullUmbraModernPatch.meanLuminance,
                    boundaryModernPatch.meanLuminance, boundaryModernPatch.meanRed, boundaryModernPatch.meanBlue);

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
                // or ground fog, true Beer-Lambert direct transmittance (<< 0.24), conservative Chandrasekhar Rayleigh
                // diffuse transmission (backscattering blue preferentially to space so surface sky is warm-neutral
                // R >= B without fabricated aerosol orange), and an Eddington zenith-to-horizon brightness gradient.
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
                    pureCarbonDioxidePatch.meanRed >= pureCarbonDioxidePatch.meanBlue &&
                    pureCarbonDioxidePatch.meanRed < pureCarbonDioxidePatch.meanBlue * 1.80;
                const bool hadeanLuminousThickSky = hadeanPatch.meanLuminance > 60.0 &&
                                                    hadeanOptics.cloudDeckAltitudeCoverageAndExtinction.z > 0.30f &&
                                                    hadeanOptics.lowerBoundaryThermalRadianceAndFogExtinction.w > 0.0f;
                const bool magmaOceanWarmUnderglow =
                    magmaDayPatch.meanLuminance > 20.0 && magmaDayPatch.meanRed > magmaDayPatch.meanBlue * 1.40 &&
                    magmaNightPatch.meanLuminance > 20.0 && magmaNightPatch.meanRed > magmaNightPatch.meanBlue * 1.40 &&
                    magmaFloodlightPatch.meanLuminance < 4.0;
                const bool silicateWarmCondensateSky =
                    silicatePatch.meanLuminance > 40.0 && silicatePatch.meanRed > silicatePatch.meanBlue * 1.20 &&
                    silicateOptics.cloudDeckAltitudeCoverageAndExtinction.z > 0.30f &&
                    silicateOptics.lowerBoundaryThermalRadianceAndFogExtinction.w > 0.0f;
                const bool orbitalLimbVisible = modernLimb.meanLuminance > vacuumLimb.meanLuminance + 20.0 &&
                                                modernLimb.meanBlue > modernLimb.meanRed * 1.30 &&
                                                hadeanLimb.meanLuminance > vacuumLimb.meanLuminance + 60.0;
                const bool orbitalDiscAndHighAltitudeFogClean =
                    modernBrightDisc.meanLuminance > modernDarkDisc.meanLuminance + 25.0 &&
                    hadeanDisc.meanLuminance > 60.0 && highAltitudeTerrainPatch.meanLuminance > 40.0 &&
                    hadeanBelowTopPatch.meanLuminance > 40.0 && hadeanAboveTopPatch.meanLuminance > 40.0 &&
                    std::abs(hadeanAboveTopPatch.meanLuminance - hadeanBelowTopPatch.meanLuminance) < 8.0 &&
                    hadeanHorizonTerrainPatch.meanLuminance > 40.0 &&
                    std::abs(hadeanHorizonTerrainPatch.meanLuminance - hadeanHorizonSkyPatch.meanLuminance) < 25.0 &&
                    hadeanHorizonTerrainPatch.meanBlue <= hadeanHorizonTerrainPatch.meanRed * 1.10 &&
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

                passed = coldWorldsZeroThermalRadiance && vacuumExactDark && modernBlueSky &&
                         eclipseDarkensDaytimeSky && particleFreeCarbonDioxideHonest && hadeanLuminousThickSky &&
                         magmaOceanWarmUnderglow && silicateWarmCondensateSky && orbitalLimbVisible &&
                         orbitalDiscAndHighAltitudeFogClean && orbitalSolarPathAttenuated && backSlopeUmbraDark &&
                         shadowBoundaryAerialPerspectiveLit;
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

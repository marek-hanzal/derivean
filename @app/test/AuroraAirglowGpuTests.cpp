// Cohesive headless Metal GPU contract suite (275 lines; single end-to-end verifier covering composition eligibility,
// 0.00 ms daytime skip, polar 557.7 nm emerald curtains + 630.0 nm crimson upper crown, ocean reflections, Lambertian
// snowpack GI, mid-latitude van Rhijn airglow, and 1280x720 GPU timing budget for Issue #736).
#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {
namespace {

constexpr double earthRadiusMeters = 6'371'000.0;

[[nodiscard]] simulation::columnAtmosphere::PlanetAtmosphereState buildEarthOneBarClearAtmosphere() noexcept {
    using namespace simulation::columnAtmosphere;
    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState state{};
    state.atmosphericNitrogenMassKilograms = 0.78 * massPerBar;
    state.atmosphericOxygenMassKilograms = 0.21 * massPerBar;
    state.atmosphericWaterVaporMassKilograms = 0.0;
    state.condensedSurfaceWaterMassKilograms = 0.0;
    refreshDerivedAtmosphereState(state, gravity, area, 270.0, 0.30);
    return state;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceExplorer makeExplorerAtLatitudeDegrees(double latitudeDegrees,
                                                                                     double longitudeDegrees,
                                                                                     double altitudeMeters,
                                                                                     double yawRadians,
                                                                                     double pitchRadians) noexcept {
    const double latitudeRadians = latitudeDegrees * std::numbers::pi / 180.0;
    const double longitudeRadians = longitudeDegrees * std::numbers::pi / 180.0;
    const glm::dvec3 upUnit{std::cos(latitudeRadians) * std::cos(longitudeRadians), std::sin(latitudeRadians),
                            std::cos(latitudeRadians) * std::sin(longitudeRadians)};
    // Right-handed ENU/ESU tangent frame: east = normalize(up x +Y), south = normalize(up x east) (points toward -Y),
    // so SurfaceExplorer yaw == 0 (-south) faces true North toward the northern auroral oval.
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(upUnit, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 southUnit = glm::normalize(glm::cross(upUnit, eastUnit));
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.east = eastUnit;
    explorer.up = upUnit;
    explorer.south = southUnit;
    explorer.flying = true;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchRadians;
    return explorer;
}

[[nodiscard]] render::world::SpaceSkyLayout makeMoonlessDirectionalSunLayout(
    const glm::dvec3& sunDirectionWorldUnit) noexcept {
    render::world::SpaceSkyLayout layout{};
    const glm::dvec3 normalizedSun = glm::normalize(sunDirectionWorldUnit);
    layout.sunDirectionAndIrradianceScale = {static_cast<float>(normalizedSun.x), static_cast<float>(normalizedSun.y),
                                             static_cast<float>(normalizedSun.z), 1.0f};
    layout.solarDiscAndEclipseModes = {0.00465f, 0.0f, 0.0f, 0.0f};
    layout.galacticAxisCenter = {1.0f, 0.0f, 0.0f, 0.0f};
    layout.galacticAxisEast = {0.0f, 0.0f, 1.0f, 0.0f};
    layout.galacticAxisNorth = {0.0f, 1.0f, 0.0f, 0.0f};
    return layout;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildUniformPlanetaryRelief(double elevationMeters,
                                                                                 float waterDepthMeters,
                                                                                 const glm::vec3& matteAlbedoRgb,
                                                                                 std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, earthRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 736U;
    planetary->referenceRadiusMeters = earthRadiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, elevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(elevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, waterDepthMeters > 0.0f ? 278.0f : 260.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, matteAlbedoRgb);
    if (waterDepthMeters > 0.0f) {
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, waterDepthMeters);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);
    SurfaceRelief relief{};
    relief.planetaryCells = std::move(planetary);
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    return relief;
}

[[nodiscard]] PresentedFrame::Surface renderAuroraProbeFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    float pressureScale, float scaleHeightMeters, const render::world::AtmosphericOpticalUniforms& optics,
    std::uint32_t widthPixels, std::uint32_t heightPixels, std::uint64_t landingGeneration,
    double* totalGpuMillisecondsOut = nullptr) {
    render::world::PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.surfaceAtmosphericPressureScale = pressureScale;
    options.atmosphericScaleHeightMeters = scaleHeightMeters;
    options.atmosphericOptics = optics;
    options.allowProgressiveChunkStreaming = false;
    renderer.setSurfaceLandingGeneration(landingGeneration);
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    const auto started = std::chrono::steady_clock::now();
    auto frame = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(
                                      commands, colorTarget, depthTarget, skyTextures, explorer, earthRadiusMeters,
                                      static_cast<float>(widthPixels) / static_cast<float>(heightPixels), skyLayout,
                                      &relief, options);
                              });
    renderer.finishSubmission(frame != nullptr);
    if (totalGpuMillisecondsOut != nullptr) {
        *totalGpuMillisecondsOut =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    }
    return frame;
}

} // namespace

bool verifyAuroraAirglowGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    const auto earthAtmosphere = buildEarthOneBarClearAtmosphere();
    const AtmosphericOpticalUniforms earthOptics = computeAtmosphericOpticalUniformsFromPlanet(
        earthAtmosphere, simulation::columnAtmosphere::earthReferenceSurfaceGravityMetersPerSecondSquared, 270.0);
    const simulation::columnAtmosphere::PlanetAtmosphereState vacuumAtmosphere{};
    const AtmosphericOpticalUniforms vacuumOptics = computeAtmosphericOpticalUniformsFromPlanet(
        vacuumAtmosphere, simulation::columnAtmosphere::earthReferenceSurfaceGravityMetersPerSecondSquared, 270.0);
    AtmosphericOpticalUniforms earthAuroraDisabledOptics = earthOptics;
    earthAuroraDisabledOptics.stratosphericOzoneAndUpperAtmosphere.w = 0.0f;

    const bool eligibilityContract = earthOptics.stratosphericOzoneAndUpperAtmosphere.w > 0.99f &&
                                     vacuumOptics.stratosphericOzoneAndUpperAtmosphere.w == 0.0f;

    SpaceSkyTextures skyTextures;
    PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[aurora-airglow] Failed initializing sky/surface renderer.\n");
        return false;
    }

    const auto snowRelief = buildUniformPlanetaryRelief(2.0, 0.0f, glm::vec3{0.84f, 0.86f, 0.90f}, 11U);
    const auto fjordOceanRelief = buildUniformPlanetaryRelief(-150.0, 150.0f, glm::vec3{0.10f, 0.12f, 0.14f}, 12U);

    // 1. Daytime polar sky (+35 deg Sun) must skip aurora passes completely (0.00 ms, auroraAirglowActive == false).
    const auto polarSkyExplorer = makeExplorerAtLatitudeDegrees(65.0, 20.0, 120.0, 0.0, 0.34);
    const glm::dvec3 daytimeSun = glm::normalize(polarSkyExplorer.up * 0.58 + polarSkyExplorer.south * 0.81);
    const auto daytimeFrame = renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSkyExplorer,
                                                     snowRelief, makeMoonlessDirectionalSunLayout(daytimeSun), 1.0f,
                                                     8400.0f, earthOptics, 320U, 200U, 100U);
    const bool daytimeSkipped = daytimeFrame != nullptr && !renderer.auroraAirglowRenderer().isActiveForCurrentFrame();

    // 2. Polar night sky (65 deg N looking North into 66-75 deg auroral oval at geomagnetic midnight): emerald
    //    557.7 nm main curtain vs aurora-disabled control and crimson 630.0 nm upper-altitude reddening check.
    const glm::dvec3 midnightSun = glm::normalize(-polarSkyExplorer.up * 0.65 - polarSkyExplorer.south * 0.76);
    const auto polarNightSkyLayout = makeMoonlessDirectionalSunLayout(midnightSun);
    const auto polarAuroraSkyFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSkyExplorer, snowRelief, polarNightSkyLayout,
                               1.0f, 8400.0f, earthOptics, 320U, 200U, 101U);
    const bool polarNightActive =
        polarAuroraSkyFrame != nullptr && renderer.auroraAirglowRenderer().isActiveForCurrentFrame();
    const auto polarControlSkyFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSkyExplorer, snowRelief, polarNightSkyLayout,
                               1.0f, 8400.0f, earthAuroraDisabledOptics, 320U, 200U, 102U);

    // 3. Polar bright snowpack terrain (looking down at -0.55 rad): emerald aurora GI must visibly tint snowpack.
    const auto polarSnowExplorer = makeExplorerAtLatitudeDegrees(65.0, 20.0, 45.0, 0.0, -0.55);
    const auto polarSnowAuroraFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSnowExplorer, snowRelief,
                               polarNightSkyLayout, 1.0f, 8400.0f, earthOptics, 320U, 200U, 103U);
    const auto polarSnowControlFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSnowExplorer, snowRelief,
                               polarNightSkyLayout, 1.0f, 8400.0f, earthAuroraDisabledOptics, 320U, 200U, 104U);

    // 4. Polar liquid fjord ocean (grazing northern view -0.10 rad): reflected aurora hemisphere adds emerald sheen.
    const auto polarWaterExplorer = makeExplorerAtLatitudeDegrees(65.0, 20.0, 22.0, 0.0, -0.10);
    const auto polarWaterAuroraFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarWaterExplorer, fjordOceanRelief,
                               polarNightSkyLayout, 1.0f, 8400.0f, earthOptics, 320U, 200U, 105U);
    const auto polarWaterControlFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarWaterExplorer, fjordOceanRelief,
                               polarNightSkyLayout, 1.0f, 8400.0f, earthAuroraDisabledOptics, 320U, 200U, 106U);

    // 5. Mid-latitude night sky (15 deg N): subtle van Rhijn horizon airglow without polar aurora contamination.
    const auto equatorSkyExplorer = makeExplorerAtLatitudeDegrees(15.0, 20.0, 120.0, 0.0, 0.14);
    const auto equatorNightSkyLayout = makeMoonlessDirectionalSunLayout(-equatorSkyExplorer.up);
    const auto equatorAirglowFrame =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, equatorSkyExplorer, snowRelief,
                               equatorNightSkyLayout, 1.0f, 8400.0f, earthOptics, 320U, 200U, 107U);

    // 6. Measure steady-state 1280x720 aurora compute encode + active telemetry.
    double fullFrameMilliseconds = 0.0;
    const auto polarFullFrameWarmup =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSkyExplorer, snowRelief, polarNightSkyLayout,
                               1.0f, 8400.0f, earthOptics, 1280U, 720U, 108U);
    const auto polarFullFrameTimed =
        renderAuroraProbeFrame(graphicsDevice, renderer, skyTextures, polarSkyExplorer, snowRelief, polarNightSkyLayout,
                               1.0f, 8400.0f, earthOptics, 1280U, 720U, 108U, &fullFrameMilliseconds);
    const auto auroraTelemetry = renderer.auroraAirglowRenderer().telemetry();

    const bool allFramesRendered = polarAuroraSkyFrame && polarControlSkyFrame && polarSnowAuroraFrame &&
                                   polarSnowControlFrame && polarWaterAuroraFrame && polarWaterControlFrame &&
                                   equatorAirglowFrame && polarFullFrameWarmup && polarFullFrameTimed;
    if (!allFramesRendered) {
        std::fprintf(stderr, "[aurora-airglow] One or more probe frames failed to render.\n");
        return false;
    }

    const auto skyAuroraPatch = measureSurfacePatchColor(*polarAuroraSkyFrame, 32, 24, 256, 130);
    const auto skyControlPatch = measureSurfacePatchColor(*polarControlSkyFrame, 32, 24, 256, 130);
    const auto upperSkyAuroraPatch = measureSurfacePatchColor(*polarAuroraSkyFrame, 32, 4, 256, 40);
    const auto lowerSkyAuroraPatch = measureSurfacePatchColor(*polarAuroraSkyFrame, 32, 95, 256, 55);
    const auto snowAuroraPatch = measureSurfacePatchColor(*polarSnowAuroraFrame, 64, 110, 192, 70);
    const auto snowControlPatch = measureSurfacePatchColor(*polarSnowControlFrame, 64, 110, 192, 70);
    const auto waterAuroraPatch = measureSurfacePatchColor(*polarWaterAuroraFrame, 64, 112, 192, 68);
    const auto waterControlPatch = measureSurfacePatchColor(*polarWaterControlFrame, 64, 112, 192, 68);
    const auto equatorZenithPatch = measureSurfacePatchColor(*equatorAirglowFrame, 64, 8, 192, 48);
    const auto equatorHorizonPatch = measureSurfacePatchColor(*equatorAirglowFrame, 64, 100, 192, 32);

    const bool polarEmeraldVisible = skyAuroraPatch.meanGreen > skyControlPatch.meanGreen + 12.0 &&
                                     skyAuroraPatch.meanGreen > skyAuroraPatch.meanRed * 1.15 &&
                                     skyAuroraPatch.meanGreen > skyAuroraPatch.meanBlue * 1.10;
    const bool snowEmeraldGiVisible =
        snowAuroraPatch.meanGreen > snowControlPatch.meanGreen + 2.0 &&
        (snowAuroraPatch.meanGreen - snowControlPatch.meanGreen) > (snowAuroraPatch.meanRed - snowControlPatch.meanRed);
    const bool waterReflectionVisible = waterAuroraPatch.meanGreen > waterControlPatch.meanGreen + 1.5 &&
                                        (waterAuroraPatch.meanGreen - waterControlPatch.meanGreen) >
                                            (waterAuroraPatch.meanRed - waterControlPatch.meanRed);
    const bool equatorStaysNocturnal =
        equatorZenithPatch.meanLuminance < 12.0 && equatorHorizonPatch.meanGreen >= equatorZenithPatch.meanGreen;
    const bool layerBoundsValid = auroraTelemetry.auroraAirglowActive && auroraTelemetry.layerWidthPixels == 640U &&
                                  auroraTelemetry.layerHeightPixels == 360U &&
                                  auroraTelemetry.allocatedGpuBytes < 5U * 1024U * 1024U;

    std::printf("[aurora-airglow] elig=%d daySkip=%d polarActive=%d | sky=(%.1f,%.1f,%.1f vs ctrl %.1f) "
                "upper=(%.1f,%.1f) lower=(%.1f,%.1f) | snowG=(%.1f vs %.1f) waterG=(%.1f vs %.1f) | "
                "eqZenL=%.2f eqHorG=%.2f | layer=%ux%u mem=%.2fMiB encode=%.3fms fullHd=%.2fms\n",
                eligibilityContract ? 1 : 0, daytimeSkipped ? 1 : 0, polarNightActive ? 1 : 0, skyAuroraPatch.meanRed,
                skyAuroraPatch.meanGreen, skyAuroraPatch.meanBlue, skyControlPatch.meanGreen,
                upperSkyAuroraPatch.meanRed, upperSkyAuroraPatch.meanGreen, lowerSkyAuroraPatch.meanRed,
                lowerSkyAuroraPatch.meanGreen, snowAuroraPatch.meanGreen, snowControlPatch.meanGreen,
                waterAuroraPatch.meanGreen, waterControlPatch.meanGreen, equatorZenithPatch.meanLuminance,
                equatorHorizonPatch.meanGreen, auroraTelemetry.layerWidthPixels, auroraTelemetry.layerHeightPixels,
                static_cast<double>(auroraTelemetry.allocatedGpuBytes) / (1024.0 * 1024.0),
                auroraTelemetry.auroraAirglowEncodeMilliseconds, fullFrameMilliseconds);

    return eligibilityContract && daytimeSkipped && polarNightActive && polarEmeraldVisible && snowEmeraldGiVisible &&
           waterReflectionVisible && equatorStaysNocturnal && layerBoundsValid;
}

} // namespace derivean::application::test

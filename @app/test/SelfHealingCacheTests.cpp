#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {
namespace {

constexpr double recoveryTestPlanetRadiusMeters = 6'371'000.0;
constexpr std::uint32_t recoveryWidthPixels = 320U;
constexpr std::uint32_t recoveryHeightPixels = 200U;

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildPlanetaryRecoveryRelief() {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        2U, recoveryTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 77U;
    planetary->referenceRadiusMeters = recoveryTestPlanetRadiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, 8.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(8.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.34f, 0.30f, 0.25f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.35f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 300.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(8.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 77U;
    relief.sourceMatterRevision = 1U;
    relief.baseRevision = 1U;
    relief.revision = 1U;
    return relief;
}

[[nodiscard]] double computeMeanAbsolutePixelDifference(const SDL_Surface& first, const SDL_Surface& second) noexcept {
    if (first.w != second.w || first.h != second.h) {
        return 255.0;
    }
    double sumAbsoluteDifference = 0.0;
    const std::size_t channelCount = static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h) * 3U;
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w * 3; ++column) {
            sumAbsoluteDifference +=
                std::abs(static_cast<double>(firstRow[column]) - static_cast<double>(secondRow[column]));
        }
    }
    return channelCount > 0U ? (sumAbsoluteDifference / static_cast<double>(channelCount)) : 0.0;
}

[[nodiscard]] bool verifyCancelledSubmissionRecoveryForRelief(render::device::GraphicsDevice& graphicsDevice,
                                                              const render::world::SpaceSkyTextures& skyTextures,
                                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                              const engine::surfaceExplorer::SurfaceRelief& relief,
                                                              const render::world::SpaceSkyLayout& skyLayout,
                                                              const render::world::PlanetSurfaceDrawOptions& options,
                                                              const char* label) {
    render::world::PlanetSurfaceRenderer cleanRenderer;
    render::world::PlanetSurfaceRenderer recoveringRenderer;
    if (!cleanRenderer.initialize(graphicsDevice) || !recoveringRenderer.initialize(graphicsDevice)) {
        cleanRenderer.release();
        recoveringRenderer.release();
        return false;
    }

    const float aspectRatio = static_cast<float>(recoveryWidthPixels) / static_cast<float>(recoveryHeightPixels);
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(recoveryWidthPixels, recoveryHeightPixels);
    const SDL_GPUTextureCreateInfo scratchColorDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = recoveryWidthPixels,
        .height = recoveryHeightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* scratchColorTarget = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &scratchColorDescription);
    if (depthTarget == nullptr || scratchColorTarget == nullptr) {
        if (scratchColorTarget != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), scratchColorTarget);
        }
        cleanRenderer.release();
        recoveringRenderer.release();
        return false;
    }

    // 1. Cold-start failed submission: encode draw, cancel command buffer, and call finishSubmission(false).
    SDL_GPUCommandBuffer* cancelledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    const bool cancelledDrawn =
        cancelledCommands != nullptr &&
        recoveringRenderer.draw(cancelledCommands, scratchColorTarget, depthTarget, skyTextures, explorer,
                                recoveryTestPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options);
    if (cancelledCommands != nullptr) {
        SDL_CancelGPUCommandBuffer(cancelledCommands);
    }
    recoveringRenderer.finishSubmission(false);
    const bool stateInvalidatedAfterCancel =
        !recoveringRenderer.sparseSignedDistanceRenderer().columnContextClipmapState().initialized &&
        recoveringRenderer.sparseSignedDistanceRenderer().activeBrickCount() == 0U;

    // 2. Retry on the recovering renderer vs. fresh clean reference renderer and verify visual parity.
    const auto renderWith = [&](render::world::PlanetSurfaceRenderer& renderer) {
        auto frame = readGpuImage(graphicsDevice, recoveryWidthPixels, recoveryHeightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                  [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                      return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                           recoveryTestPlanetRadiusMeters, aspectRatio, skyLayout,
                                                           &relief, options);
                                  });
        renderer.finishSubmission(static_cast<bool>(frame));
        return frame;
    };

    const std::size_t allocatedAfterCancelBytes = recoveringRenderer.adaptiveTerrainRenderer().allocatedGpuBytes();
    const auto recoveredFrame = renderWith(recoveringRenderer);
    const auto referenceFrame = renderWith(cleanRenderer);
    const bool noBufferLeakOnCancelRetry =
        recoveringRenderer.adaptiveTerrainRenderer().allocatedGpuBytes() == allocatedAfterCancelBytes &&
        allocatedAfterCancelBytes > 0U;
    const bool clipmapRecovered = recoveringRenderer.sparseSignedDistanceRenderer().hasValidColumnContextClipmap() &&
                                  recoveringRenderer.adaptiveTerrainRenderer().isReadyForCurrentFrame() &&
                                  noBufferLeakOnCancelRetry;
    const double groundLuminance =
        recoveredFrame ? measureSurfacePatchColor(*recoveredFrame, 60, 125, 200, 65).meanLuminance : 0.0;
    const double meanDifference = (recoveredFrame && referenceFrame)
                                      ? computeMeanAbsolutePixelDifference(*recoveredFrame, *referenceFrame)
                                      : 255.0;

    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), scratchColorTarget);
    cleanRenderer.release();
    recoveringRenderer.release();

    const bool passed = cancelledDrawn && stateInvalidatedAfterCancel && clipmapRecovered &&
                        recoveredFrame != nullptr && referenceFrame != nullptr && groundLuminance > 12.0 &&
                        meanDifference < 1.5;
    std::printf("  [self-healing-cache] %-14s cancelledDrawn=%d invalidated=%d clipmapRecovered=%d "
                "groundLum=%.1f meanDiff=%.3f\n",
                label, cancelledDrawn ? 1 : 0, stateInvalidatedAfterCancel ? 1 : 0, clipmapRecovered ? 1 : 0,
                groundLuminance, meanDifference);
    return passed;
}

} // namespace

bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::columnAtmosphere;
    render::world::SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const double area = earthReferenceSurfaceAreaSquareMeters;
    const double gravity = earthReferenceSurfaceGravityMetersPerSecondSquared;
    const double massPerBar = standardAtmospherePascals * (area / gravity);
    PlanetAtmosphereState earthAtmosphere{};
    earthAtmosphere.atmosphericNitrogenMassKilograms = 0.79 * massPerBar;
    earthAtmosphere.atmosphericCarbonDioxideMassKilograms = 0.0004 * massPerBar;
    earthAtmosphere.atmosphericWaterVaporMassKilograms = 0.012 * massPerBar;
    earthAtmosphere.condensedSurfaceWaterMassKilograms = earthReferenceOceanMassKilograms;
    refreshDerivedAtmosphereState(earthAtmosphere, gravity, area, 288.0, 0.08);
    auto clearEarthOptics = render::world::computeAtmosphericOpticalUniformsFromPlanet(earthAtmosphere, gravity, 288.0);
    clearEarthOptics.cloudDeckAltitudeCoverageAndExtinction.z = 0.0f;
    clearEarthOptics.highCirrusAltitudeOpticalDepthCoverageAndAsymmetry.z = 0.0f;

    render::world::PlanetSurfaceDrawOptions drawOptions{};
    drawOptions.exposureAdaptationDeltaSeconds = 0.0f;
    drawOptions.surfaceAtmosphericPressureScale =
        static_cast<float>(earthAtmosphere.surfacePressurePascals / standardAtmospherePascals);
    drawOptions.atmosphericScaleHeightMeters = static_cast<float>(earthAtmosphere.scaleHeightMeters);
    drawOptions.atmosphericOptics = clearEarthOptics;

    const auto explorer = makeTestSurfaceExplorer(true, 32.0, 0.35, -0.32);
    const auto sunlitSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.58, 0.78, 0.22}));
    const auto planetaryRelief = buildPlanetaryRecoveryRelief();
    const auto syntheticRelief =
        buildSyntheticSurfaceRelief(explorer, recoveryTestPlanetRadiusMeters, 8.0, 64U, 2U,
                                    [](double eastMeters, double, double& elevationMetersOut,
                                       float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                        elevationMetersOut = (eastMeters > 40.0 && eastMeters < 100.0) ? 35.0 : 0.0;
                                        temperatureKelvinOut = 285.0f;
                                        matteAlbedoOut = {0.34f, 0.30f, 0.26f};
                                    });

    const bool planetaryPassed = verifyCancelledSubmissionRecoveryForRelief(
        graphicsDevice, skyTextures, explorer, planetaryRelief, sunlitSky, drawOptions, "planetary");
    const bool syntheticPassed = verifyCancelledSubmissionRecoveryForRelief(
        graphicsDevice, skyTextures, explorer, syntheticRelief, sunlitSky, drawOptions, "non-planetary");

    skyTextures.release();
    return planetaryPassed && syntheticPassed;
}

} // namespace derivean::application::test

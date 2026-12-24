// Cohesive volumetric plume, faceted dual-contoured rock boulder, and static-chunk magma crust GPU parity tests:
// verifies zero-leakage idle invariance, incandescent impact plasma, sunlit rockfall dust, inside-box right-handed
// fissure plume rendering, cold dry fissure zero-radiance emission, depth occlusion, GPU budget, 8-archetype faceted
// dual-contoured boulder shading & 1800 K hot ejecta emission, and static-chunk magma crust seed/dry gating.
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceExplorer;

constexpr double plumeTestPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] PresentedFrame::Surface renderSurfaceWithPlumes(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const SurfaceExplorer& explorer, const SurfaceRelief& relief,
    const render::world::SpaceSkyLayout& skyLayout, bool daylightEnabled,
    std::span<const VolumetricPlumeInstance> plumes,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> dynamicVoxels = {}) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = daylightEnabled;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.volumetricPlumes = plumes;
    options.dynamicVoxels = dynamicVoxels;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(320U, 200U);
    if (depthTarget == nullptr) {
        return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
    }
    auto image = readGpuImage(graphicsDevice, 320U, 200U, {0.0f, 0.0f, 0.0f, 1.0f},
                              [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                  return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                       stream, plumeTestPlanetRadiusMeters, 320.0f / 200.0f, skyLayout,
                                                       &relief, options);
                              });
    renderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] std::size_t countDifferingPixels(const SDL_Surface& first, const SDL_Surface& second) noexcept {
    if (first.w != second.w || first.h != second.h) {
        return static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
    }
    std::size_t differingCount = 0U;
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w * 3; column += 3) {
            differingCount += (firstRow[column] != secondRow[column] || firstRow[column + 1] != secondRow[column + 1] ||
                               firstRow[column + 2] != secondRow[column + 2])
                                  ? 1U
                                  : 0U;
        }
    }
    return differingCount;
}

struct BoulderShadingSpreadStatistics {
    std::size_t coveredPixelCount = 0U;
    double meanLuminance = 0.0;
    double minimumLuminance = 255.0;
    double maximumLuminance = 0.0;
    double luminanceStandardDeviation = 0.0;
    double meanRed = 0.0;
    double meanBlue = 0.0;
    double meanInteriorHighFrequencyDifference = 0.0;
};

[[nodiscard]] double computeRgbLuminance(const std::uint8_t* pixel) noexcept {
    return 0.2126 * static_cast<double>(pixel[0]) + 0.7152 * static_cast<double>(pixel[1]) +
           0.0722 * static_cast<double>(pixel[2]);
}

[[nodiscard]] bool pixelsDiffer(const std::uint8_t* first, const std::uint8_t* second) noexcept {
    return first[0] != second[0] || first[1] != second[1] || first[2] != second[2];
}

[[nodiscard]] BoulderShadingSpreadStatistics measureDifferingBoulderPixels(const SDL_Surface& baseline,
                                                                           const SDL_Surface& rendered) noexcept {
    BoulderShadingSpreadStatistics statistics{};
    if (baseline.w != rendered.w || baseline.h != rendered.h) {
        return statistics;
    }
    double sumLuminance = 0.0;
    double sumSquaredLuminance = 0.0;
    double sumRed = 0.0;
    double sumBlue = 0.0;
    double sumHighFrequencyDifference = 0.0;
    std::size_t interiorPixelCount = 0U;
    for (int row = 0; row < rendered.h; ++row) {
        const auto* baseRow = static_cast<const std::uint8_t*>(baseline.pixels) + row * baseline.pitch;
        const auto* drawnRow = static_cast<const std::uint8_t*>(rendered.pixels) + row * rendered.pitch;
        for (int column = 0; column < rendered.w; ++column) {
            const int byteOffset = column * 3;
            if (!pixelsDiffer(baseRow + byteOffset, drawnRow + byteOffset)) {
                continue;
            }
            const double red = static_cast<double>(drawnRow[byteOffset]);
            const double blue = static_cast<double>(drawnRow[byteOffset + 2]);
            const double luminance = computeRgbLuminance(drawnRow + byteOffset);
            statistics.minimumLuminance = std::min(statistics.minimumLuminance, luminance);
            statistics.maximumLuminance = std::max(statistics.maximumLuminance, luminance);
            sumLuminance += luminance;
            sumSquaredLuminance += luminance * luminance;
            sumRed += red;
            sumBlue += blue;
            ++statistics.coveredPixelCount;
            if (column > 0 && column + 1 < rendered.w &&
                pixelsDiffer(baseRow + (column - 1) * 3, drawnRow + (column - 1) * 3) &&
                pixelsDiffer(baseRow + (column + 1) * 3, drawnRow + (column + 1) * 3)) {
                const double leftLuminance = computeRgbLuminance(drawnRow + (column - 1) * 3);
                const double rightLuminance = computeRgbLuminance(drawnRow + (column + 1) * 3);
                sumHighFrequencyDifference += std::abs(luminance - 0.5 * (leftLuminance + rightLuminance));
                ++interiorPixelCount;
            }
        }
    }
    if (statistics.coveredPixelCount > 0U) {
        const double inverseCount = 1.0 / static_cast<double>(statistics.coveredPixelCount);
        statistics.meanLuminance = sumLuminance * inverseCount;
        const double variance =
            std::max(0.0, sumSquaredLuminance * inverseCount - statistics.meanLuminance * statistics.meanLuminance);
        statistics.luminanceStandardDeviation = std::sqrt(variance);
        statistics.meanRed = sumRed * inverseCount;
        statistics.meanBlue = sumBlue * inverseCount;
    }
    if (interiorPixelCount > 0U) {
        statistics.meanInteriorHighFrequencyDifference =
            sumHighFrequencyDifference / static_cast<double>(interiorPixelCount);
    }
    return statistics;
}

[[nodiscard]] engine::surfaceBolides::DynamicSurfaceVoxelInstance makeTestRockBoulder(
    const SurfaceExplorer& explorer, double eastMeters, double upMeters, double southMeters, float diameterMeters,
    float temperatureKelvin, glm::vec3 matteAlbedoRgb, std::uint32_t materialSeed, float yawRadians,
    float pitchRadians) noexcept {
    const glm::dvec3 chartPositionMeters = explorer.east * eastMeters +
                                           explorer.up * (plumeTestPlanetRadiusMeters + upMeters) +
                                           explorer.south * southMeters;
    const glm::quat orientation = glm::angleAxis(yawRadians, glm::vec3{0.0f, 1.0f, 0.0f}) *
                                  glm::angleAxis(pitchRadians, glm::vec3{1.0f, 0.0f, 0.0f});
    return engine::surfaceBolides::DynamicSurfaceVoxelInstance{
        .worldPositionMeters = chartPositionMeters,
        .worldOrientation = glm::normalize(orientation),
        .voxelEdgeMeters = diameterMeters,
        .matteAlbedoRgb = matteAlbedoRgb,
        .temperatureKelvin = temperatureKelvin,
        .materialSeed = materialSeed,
    };
}

[[nodiscard]] bool verifyFacetedRockBouldersGpu(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const SurfaceExplorer& explorer,
    const SurfaceRelief& flatRelief, const SurfaceRelief& wallRelief, const render::world::SpaceSkyLayout& sunlitSky,
    const SDL_Surface& daylightBaseline, const SDL_Surface& nightBaseline, const SDL_Surface& wallNightBaseline) {
    const render::world::DynamicBoulderAtlasData& atlas = render::world::acquireSharedDynamicBoulderAtlas();
    bool atlasValid = atlas.totalVertexCount > 0U &&
                      atlas.totalVertexCount < std::numeric_limits<std::uint16_t>::max() &&
                      atlas.totalTriangleCount > 0U;
    for (const auto& range : atlas.archetypeRanges) {
        atlasValid = atlasValid && range.indexCount > 0U && (range.indexCount % 3U) == 0U;
    }

    // Daylight cold rockfall showcase across all 8 archetypes in scrambled order with duplicate archetype instances
    // (verifies stable bucketing, nonzero firstInstanceOffset + instanceIdentifier, back-face culling, and faceting).
    constexpr std::array<std::uint32_t, 10U> boulderArchetypeSeeds{7U, 2U, 5U, 0U, 3U, 6U, 1U, 4U, 3U, 7U};
    std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance> daylightBoulders;
    daylightBoulders.reserve(boulderArchetypeSeeds.size());
    for (std::size_t boulderIndex = 0U; boulderIndex < boulderArchetypeSeeds.size(); ++boulderIndex) {
        const double laneSouthMeters = (static_cast<double>(boulderIndex % 5U) - 2.0) * 3.6;
        const double depthEastMeters = (boulderIndex < 5U) ? 10.5 : 15.5;
        const double heightUpMeters = (boulderIndex < 5U) ? 9.6 : 11.2;
        daylightBoulders.push_back(
            makeTestRockBoulder(explorer, depthEastMeters, heightUpMeters, laneSouthMeters, 3.0f, 290.0f,
                                {0.42f, 0.39f, 0.35f}, boulderArchetypeSeeds[boulderIndex],
                                0.45f * static_cast<float>(boulderIndex), 0.31f * static_cast<float>(boulderIndex)));
    }
    const auto daylightBoulderFrame = renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer,
                                                              flatRelief, sunlitSky, true, {}, daylightBoulders);
    if (!daylightBoulderFrame) {
        return false;
    }
    const BoulderShadingSpreadStatistics daylightStatistics =
        measureDifferingBoulderPixels(daylightBaseline, *daylightBoulderFrame);

    // Night glowing 1800 K hot ejecta across all 8 archetypes (verifies all 8 buckets + warm Planck emission).
    std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance> hotEjectaBoulders = daylightBoulders;
    for (auto& boulder : hotEjectaBoulders) {
        boulder.temperatureKelvin = 1'800.0f;
        boulder.materialSeed += 16U;
    }
    const auto nightHotBoulderFrame = renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer,
                                                              flatRelief, sunlitSky, false, {}, hotEjectaBoulders);
    if (!nightHotBoulderFrame) {
        return false;
    }
    const BoulderShadingSpreadStatistics hotEjectaStatistics =
        measureDifferingBoulderPixels(nightBaseline, *nightHotBoulderFrame);

    // Depth occlusion check: a hot glowing boulder behind the +28 m rock wall must stay occluded.
    const auto occludedBoulder =
        makeTestRockBoulder(explorer, 42.0, 8.0, 0.0, 4.0f, 1'800.0f, {0.35f, 0.32f, 0.30f}, 3U, 0.2f, 0.4f);
    const auto wallOccludedBoulderFrame =
        renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer, wallRelief, sunlitSky, false, {},
                                std::span{&occludedBoulder, 1U});
    if (!wallOccludedBoulderFrame) {
        return false;
    }
    const std::size_t occludedDifferingPixels = countDifferingPixels(wallNightBaseline, *wallOccludedBoulderFrame);

    const double daylightLuminanceSpan = daylightStatistics.maximumLuminance - daylightStatistics.minimumLuminance;

    // Flat materialSeed safety check: normal-float (0x3F800001, 0x41234567) and quiet-NaN (0x7FC01234, 0x7FC01231)
    // seeds must render cleanly without NaN collapse, preserve smooth intra-facet grain, and vary per-seed tone.
    constexpr std::array<std::uint32_t, 4U> trickyMaterialSeeds{0x3F800001U, 0x41234567U, 0x7FC01234U, 0x7FC01231U};
    std::array<PresentedFrame::Surface, 4U> trickySeedFrames{
        PresentedFrame::Surface{nullptr, SDL_DestroySurface},
        PresentedFrame::Surface{nullptr, SDL_DestroySurface},
        PresentedFrame::Surface{nullptr, SDL_DestroySurface},
        PresentedFrame::Surface{nullptr, SDL_DestroySurface},
    };
    std::array<BoulderShadingSpreadStatistics, 4U> trickySeedStatistics{};
    for (std::size_t seedIndex = 0U; seedIndex < trickyMaterialSeeds.size(); ++seedIndex) {
        const auto testBoulder = makeTestRockBoulder(explorer, 7.2, 9.6, 0.0, 3.8f, 290.0f, {0.42f, 0.39f, 0.35f},
                                                     trickyMaterialSeeds[seedIndex], 0.35f, 0.25f);
        trickySeedFrames[seedIndex] =
            renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer, flatRelief, sunlitSky, true, {},
                                    std::span{&testBoulder, 1U});
        if (!trickySeedFrames[seedIndex]) {
            return false;
        }
        trickySeedStatistics[seedIndex] = measureDifferingBoulderPixels(daylightBaseline, *trickySeedFrames[seedIndex]);
    }
    bool seedEncodingValid = true;
    for (const auto& statistics : trickySeedStatistics) {
        seedEncodingValid = seedEncodingValid && statistics.coveredPixelCount > 1'500U &&
                            statistics.meanLuminance > 25.0 && statistics.meanLuminance < 245.0 &&
                            statistics.meanInteriorHighFrequencyDifference < 4.0;
    }
    const std::size_t sameArchetypeSeedDifference = countDifferingPixels(*trickySeedFrames[0], *trickySeedFrames[3]);
    const double sameArchetypeToneDelta =
        std::abs(trickySeedStatistics[0].meanLuminance - trickySeedStatistics[3].meanLuminance);
    seedEncodingValid = seedEncodingValid && sameArchetypeSeedDifference > 500U && sameArchetypeToneDelta > 0.4;

    // Cancelled-command-buffer rollback check on a fresh renderer whose boulder atlas has not been uploaded yet.
    bool rollbackRecovered = false;
    {
        render::world::PlanetSurfaceRenderer rollbackRenderer;
        if (rollbackRenderer.initialize(graphicsDevice)) {
            const SDL_GPUTextureCreateInfo scratchColorInformation{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = graphicsDevice.swapchainFormat(),
                .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
                .width = 320U,
                .height = 200U,
                .layer_count_or_depth = 1U,
                .num_levels = 1U,
                .sample_count = SDL_GPU_SAMPLECOUNT_1,
            };
            SDL_GPUTexture* scratchColor =
                SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &scratchColorInformation);
            SDL_GPUTexture* scratchDepth = graphicsDevice.prepareDepthTarget(320U, 200U);
            if (scratchColor != nullptr && scratchDepth != nullptr) {
                SurfaceChunkStream rollbackStream{};
                updateSurfaceChunkStream(rollbackStream, explorer.chartMeters, explorer.altitudeMeters);
                render::world::PlanetSurfaceDrawOptions rollbackOptions{};
                rollbackOptions.daylightEnabled = true;
                rollbackOptions.exposureAdaptationDeltaSeconds = 0.0f;
                rollbackOptions.dynamicVoxels = daylightBoulders;
                SDL_GPUCommandBuffer* cancelledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const bool cancelledDrawn =
                    cancelledCommands != nullptr &&
                    rollbackRenderer.draw(cancelledCommands, scratchColor, scratchDepth, skyTextures, explorer,
                                          rollbackStream, plumeTestPlanetRadiusMeters, 320.0f / 200.0f, sunlitSky,
                                          &flatRelief, rollbackOptions);
                if (cancelledCommands != nullptr) {
                    SDL_CancelGPUCommandBuffer(cancelledCommands);
                }
                rollbackRenderer.finishSubmission(false);
                SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), scratchColor);

                const auto recoveredFrame =
                    renderSurfaceWithPlumes(graphicsDevice, rollbackRenderer, skyTextures, explorer, flatRelief,
                                            sunlitSky, true, {}, daylightBoulders);
                const std::size_t recoveredBaselineDifference =
                    recoveredFrame ? countDifferingPixels(*daylightBoulderFrame, *recoveredFrame) : 999'999U;
                rollbackRecovered = cancelledDrawn && recoveredFrame && recoveredBaselineDifference == 0U;
            } else if (scratchColor != nullptr) {
                SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), scratchColor);
            }
            rollbackRenderer.release();
        }
    }

    const bool passed = atlasValid && daylightStatistics.coveredPixelCount > 1'500U && daylightLuminanceSpan > 35.0 &&
                        daylightStatistics.luminanceStandardDeviation > 8.0 &&
                        hotEjectaStatistics.coveredPixelCount > 1'500U && hotEjectaStatistics.meanLuminance > 35.0 &&
                        hotEjectaStatistics.meanRed > hotEjectaStatistics.meanBlue + 10.0 &&
                        occludedDifferingPixels < 32U && seedEncodingValid && rollbackRecovered;
    std::printf("  [faceted-boulders-gpu] atlas=(verts=%u tris=%u bytes=%zu) | dayPixels=%zu lum=[%.1f..%.1f] "
                "std=%.1f | hot1800KPixels=%zu lum=%.1f (R=%.1f B=%.1f) | wallOccludedDiff=%zu | "
                "trickySeeds=(lum=[%.1f,%.1f,%.1f,%.1f] hfDiff=[%.2f,%.2f,%.2f,%.2f] sameArchDiff=%zu toneDelta=%.2f) "
                "| cancelRollbackOk=%d\n",
                atlas.totalVertexCount, atlas.totalTriangleCount,
                atlas.packedVertexWords.size() * sizeof(glm::vec4) +
                    atlas.triangleIndices.size() * sizeof(std::uint16_t),
                daylightStatistics.coveredPixelCount, daylightStatistics.minimumLuminance,
                daylightStatistics.maximumLuminance, daylightStatistics.luminanceStandardDeviation,
                hotEjectaStatistics.coveredPixelCount, hotEjectaStatistics.meanLuminance, hotEjectaStatistics.meanRed,
                hotEjectaStatistics.meanBlue, occludedDifferingPixels, trickySeedStatistics[0].meanLuminance,
                trickySeedStatistics[1].meanLuminance, trickySeedStatistics[2].meanLuminance,
                trickySeedStatistics[3].meanLuminance, trickySeedStatistics[0].meanInteriorHighFrequencyDifference,
                trickySeedStatistics[1].meanInteriorHighFrequencyDifference,
                trickySeedStatistics[2].meanInteriorHighFrequencyDifference,
                trickySeedStatistics[3].meanInteriorHighFrequencyDifference, sameArchetypeSeedDifference,
                sameArchetypeToneDelta, rollbackRecovered ? 1 : 0);
    return passed;
}

[[nodiscard]] VolumetricPlumeInstance makeTestPlume(const SurfaceExplorer& explorer, double eastOffsetMeters,
                                                    VolumetricPlumeKind plumeKind, float elapsedAgeSeconds,
                                                    float totalLifetimeSeconds, float radiusMeters, float heightMeters,
                                                    float peakTemperatureKelvin, glm::vec3 albedoRgb) noexcept {
    const glm::dvec3 unit =
        glm::normalize(explorer.up + explorer.east * (eastOffsetMeters / plumeTestPlanetRadiusMeters));
    return {unit * plumeTestPlanetRadiusMeters,
            unit,
            explorer.east,
            explorer.south,
            plumeKind,
            elapsedAgeSeconds,
            totalLifetimeSeconds,
            radiusMeters,
            heightMeters,
            peakTemperatureKelvin,
            9.81f,
            0.0f,
            1.0f,
            0.0f,
            albedoRgb,
            12345U};
}

[[nodiscard]] double measureMeanFrameMilliseconds(render::device::GraphicsDevice& graphicsDevice,
                                                  render::world::PlanetSurfaceRenderer& renderer,
                                                  const render::world::SpaceSkyTextures& skyTextures,
                                                  SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
                                                  const SurfaceExplorer& explorer, const SurfaceRelief& relief,
                                                  const render::world::SpaceSkyLayout& skyLayout,
                                                  std::span<const VolumetricPlumeInstance> plumes, int iterations) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = true;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.volumetricPlumes = plumes;
    const auto submitOne = [&](bool waitFence) {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const bool drawn = renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer, stream,
                                         plumeTestPlanetRadiusMeters, 640.0f / 360.0f, skyLayout, &relief, options);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.finishSubmission(false);
        } else if (waitFence) {
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
            renderer.finishSubmission(fence != nullptr);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            }
        } else {
            renderer.finishSubmission(SDL_SubmitGPUCommandBuffer(commands));
        }
    };
    for (int warmup = 0; warmup < 6; ++warmup) {
        submitOne(warmup == 5);
    }
    const auto start = std::chrono::steady_clock::now();
    for (int iteration = 0; iteration < iterations; ++iteration) {
        submitOne(iteration + 1 == iterations);
    }
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() /
           static_cast<double>(std::max(iterations, 1));
}

} // namespace

bool verifyVolumetricPlumeGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[volumetric-plume-gpu] Failed to initialize GPU renderer or sky textures.\n");
        return false;
    }

    const SurfaceExplorer explorer = makeTestSurfaceExplorer(true, 10.0, 0.5 * std::numbers::pi, -0.08);
    const auto buildTestRelief = [&](std::uint64_t revision, bool withWall) {
        return buildSyntheticSurfaceRelief(explorer, plumeTestPlanetRadiusMeters, 2.0, 128U, revision,
                                           [withWall](double eastMeters, double, double& elevationMetersOut,
                                                      float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                               elevationMetersOut =
                                                   (withWall && eastMeters >= 14.0 && eastMeters <= 24.0) ? 28.0 : 0.0;
                                               temperatureKelvinOut = 275.0f;
                                               matteAlbedoOut = {0.16f, 0.15f, 0.14f};
                                           });
    };
    const SurfaceRelief flatRelief = buildTestRelief(501U, false);
    const SurfaceRelief wallRelief = buildTestRelief(502U, true);
    const auto sunlitSky = makeDirectionalSunSkyLayout(glm::normalize(explorer.up * 0.7 + explorer.south * 0.6));

    const auto render = [&](const SurfaceRelief& relief, bool daylight,
                            std::span<const VolumetricPlumeInstance> plumes) {
        return renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, explorer, relief, sunlitSky, daylight,
                                       plumes);
    };

    // 1. Idle zero-leakage invariance: empty list & expired plume must be bit-exact with baseline.
    const auto idleBaseline = render(flatRelief, true, {});
    const auto idleRepeat = render(flatRelief, true, {});
    const VolumetricPlumeInstance expiredPlume =
        makeTestPlume(explorer, 38.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 9.5f, 4.0f, 12.0f, 26.0f, 2600.0f,
                      {0.26f, 0.24f, 0.22f});
    const auto expiredFrame = render(flatRelief, true, std::span{&expiredPlume, 1U});
    if (!idleBaseline || !idleRepeat || !expiredFrame) {
        return false;
    }
    const std::size_t idleRepeatDiff = countDifferingPixels(*idleBaseline, *idleRepeat);
    const std::size_t expiredDiff = countDifferingPixels(*idleBaseline, *expiredFrame);

    // 2. Active incandescent impact plasma + dust curtain & sunlit rockfall dust cloud.
    const VolumetricPlumeInstance plasmaPlume =
        makeTestPlume(explorer, 38.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.22f, 4.2f, 12.0f, 26.0f, 2800.0f,
                      {0.28f, 0.25f, 0.22f});
    const auto nightIdle = render(flatRelief, false, {});
    const auto nightPlasma = render(flatRelief, false, std::span{&plasmaPlume, 1U});
    const VolumetricPlumeInstance dustPlume = makeTestPlume(explorer, 34.0, VolumetricPlumeKind::RockfallDustCloud,
                                                            1.0f, 5.0f, 11.0f, 18.0f, 275.0f, {0.42f, 0.39f, 0.35f});
    const auto dayDust = render(flatRelief, true, std::span{&dustPlume, 1U});
    if (!nightIdle || !nightPlasma || !dayDust) {
        return false;
    }
    const auto nightIdleCenter = measureSurfacePatchColor(*nightIdle, 110, 60, 100, 90);
    const auto nightPlasmaCenter = measureSurfacePatchColor(*nightPlasma, 110, 60, 100, 90);
    const auto dayIdleCenter = measureSurfacePatchColor(*idleBaseline, 110, 60, 100, 90);
    const auto dayDustCenter = measureSurfacePatchColor(*dayDust, 110, 60, 100, 90);

    // 3. Soft D32_FLOAT depth-clip occlusion behind a +28 m intervening rock ridge.
    const VolumetricPlumeInstance occludedPlume =
        makeTestPlume(explorer, 46.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.22f, 4.2f, 10.0f, 18.0f, 2800.0f,
                      {0.28f, 0.25f, 0.22f});
    const auto wallIdle = render(wallRelief, false, {});
    const auto wallOccluded = render(wallRelief, false, std::span{&occludedPlume, 1U});
    if (!wallIdle || !wallOccluded) {
        return false;
    }
    const auto wallIdleCore = measureSurfacePatchColor(*wallIdle, 130, 85, 60, 60);
    const auto wallOccludedCore = measureSurfacePatchColor(*wallOccluded, 130, 85, 60, 60);

    // 3b. Inside-box camera render test for buildFissureVolumetricPlumeInstance (right-handed basis under
    // SDL_GPU_CULLMODE_FRONT) + cold dry fissure zero-thermal-radiance test at night.
    const SurfaceExplorer insideBoxExplorer = makeTestSurfaceExplorer(true, 1.8, 0.5 * std::numbers::pi, -0.06);
    const glm::dvec3 fissureCenterUnit =
        glm::normalize(insideBoxExplorer.up + insideBoxExplorer.east * (4.0 / plumeTestPlanetRadiusMeters));
    AuthoritativeMeltAvailabilitySample hotFissureMelt{};
    hotFissureMelt.hasAuthoritativeShallowMelt = true;
    hotFissureMelt.meltTemperatureKelvin = 1'950.0;
    hotFissureMelt.availableMeltThicknessMeters = 1.0;
    const PersistentSeismicFissureEdit hotFissureEdit = buildBrittleSeismicFissureEdit(
        9901U, {1'000, 0.0}, fissureCenterUnit, insideBoxExplorer.east, plumeTestPlanetRadiusMeters, 6.4,
        LocalCrustalElasticProperties{}, hotFissureMelt);
    VolumetricPlumeInstance hotFissurePlume =
        buildFissureVolumetricPlumeInstance(hotFissureEdit, fissureCenterUnit * plumeTestPlanetRadiusMeters, 9.81, 0.0);
    hotFissurePlume.elapsedAgeSeconds = 1.2f;
    VolumetricPlumeInstance coldFissurePlume = hotFissurePlume;
    coldFissurePlume.emergentMeltGlowTemperatureKelvin = 0.0f;
    coldFissurePlume.peakTemperatureKelvin = 275.0f;

    const auto insideNightIdle = renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer,
                                                         flatRelief, sunlitSky, false, {});
    const auto insideNightHotFissure =
        renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer, flatRelief, sunlitSky, false,
                                std::span{&hotFissurePlume, 1U});
    const auto insideNightColdFissure =
        renderSurfaceWithPlumes(graphicsDevice, renderer, skyTextures, insideBoxExplorer, flatRelief, sunlitSky, false,
                                std::span{&coldFissurePlume, 1U});
    if (!insideNightIdle || !insideNightHotFissure || !insideNightColdFissure) {
        return false;
    }
    const auto insideIdlePatch = measureSurfacePatchColor(*insideNightIdle, 90, 75, 140, 85);
    const auto insideHotFissurePatch = measureSurfacePatchColor(*insideNightHotFissure, 90, 75, 140, 85);
    const auto insideColdFissurePatch = measureSurfacePatchColor(*insideNightColdFissure, 90, 75, 140, 85);
    const std::size_t insideHotDiffPixels = countDifferingPixels(*insideNightIdle, *insideNightHotFissure);
    const bool insideBoxFissureVisible =
        glm::dot(glm::cross(hotFissurePlume.localEastUnit, hotFissurePlume.localUpUnit),
                 hotFissurePlume.localSouthUnit) > 0.99 &&
        insideHotDiffPixels > 2'000U && insideHotFissurePatch.meanLuminance > insideIdlePatch.meanLuminance + 2.0 &&
        insideHotFissurePatch.meanLuminance > insideColdFissurePatch.meanLuminance + 2.0 &&
        insideHotFissurePatch.meanRed > insideHotFissurePatch.meanBlue;
    // Cold dry fissure with emergentMeltGlowTemperatureKelvin == 0 must emit zero thermal radiance (night luminance
    // cannot increase above ambient dark dust scattering).
    const bool coldNightFissureZeroGlow = insideColdFissurePatch.meanLuminance <= insideIdlePatch.meanLuminance + 1.0;

    // 3c. Static-chunk magma crust authoritative gating & persistent planetSeed parity (independent of
    // sourceRunIdentity).
    const auto crustGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, plumeTestPlanetRadiusMeters);
    bool staticChunkCrustParity = false;
    if (crustGrid && crustGrid->totalCellCount > 0U) {
        const std::size_t cellCount = crustGrid->totalCellCount;
        const std::vector<double> flatElevations(cellCount, 0.0);
        const std::vector<double> hotDryTemperatures(cellCount, 1'340.0);
        const std::vector<glm::vec3> rockAlbedos(cellCount, glm::vec3{0.22f, 0.20f, 0.18f});
        PlanetarySurfaceRelief dryPlanetary =
            buildPlanetarySurfaceRelief(crustGrid, plumeTestPlanetRadiusMeters, flatElevations, hotDryTemperatures,
                                        rockAlbedos, true, {}, {}, {}, false, 0U, {}, nullptr, nullptr, 1U, 7U, 42U);
        SurfaceRelief dryRelief{};
        dryRelief.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(dryPlanetary);
        const auto dryContext = render::world::makeChunkMagmaCrustContext(dryRelief, dryRelief.planetaryCells.get(),
                                                                          plumeTestPlanetRadiusMeters);
        SurfaceMaterialSample isolatedDrySample{};
        isolatedDrySample.surfaceTemperatureKelvin = 1'340.0f;
        isolatedDrySample.matteAlbedoRgb = {0.22f, 0.20f, 0.18f};
        double isolatedDryElevation = 12.5;
        const bool dryApplied = render::world::applyChunkMagmaCrustToPlanetarySample(
            dryContext, explorer.up, 0.25, isolatedDrySample, isolatedDryElevation);
        const bool isolatedDryUntouched = !dryApplied && isolatedDryElevation == 12.5 &&
                                          isolatedDrySample.surfaceTemperatureKelvin == 1'340.0f &&
                                          isolatedDrySample.matteAlbedoRgb == glm::vec3{0.22f, 0.20f, 0.18f};

        PlanetarySurfaceRelief moltenRunOne = dryPlanetary;
        moltenRunOne.cellSurfaceTemperaturesKelvin.assign(cellCount, 1'950.0f);
        moltenRunOne.cellMobileFluidDepthMeters.assign(cellCount, 20.0f);
        moltenRunOne.cellLiquidMassFractions.assign(cellCount, 0.90f);
        moltenRunOne.cellSolidusTemperaturesKelvin.assign(cellCount, 1'380.0f);
        moltenRunOne.cellLiquidusTemperaturesKelvin.assign(cellCount, 2'050.0f);
        moltenRunOne.cellMeltPercolationThresholds.assign(cellCount, 0.40f);
        moltenRunOne.cellHasNearbyMoltenFluid.assign(cellCount, 1U);
        refreshPlanetarySurfaceReliefBounds(moltenRunOne);

        PlanetarySurfaceRelief moltenRunTwo = moltenRunOne;
        moltenRunTwo.sourceRunIdentity = 999'999U;
        SurfaceRelief reliefRunOne{};
        reliefRunOne.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(moltenRunOne);
        SurfaceRelief reliefRunTwo{};
        reliefRunTwo.planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(moltenRunTwo);
        const auto contextRunOne = render::world::makeChunkMagmaCrustContext(
            reliefRunOne, reliefRunOne.planetaryCells.get(), plumeTestPlanetRadiusMeters);
        const auto contextRunTwo = render::world::makeChunkMagmaCrustContext(
            reliefRunTwo, reliefRunTwo.planetaryCells.get(), plumeTestPlanetRadiusMeters);
        SurfaceMaterialSample moltenSampleOne{};
        moltenSampleOne.surfaceTemperatureKelvin = 1'950.0f;
        moltenSampleOne.matteAlbedoRgb = {0.22f, 0.20f, 0.18f};
        moltenSampleOne.mobileFluidDepthMeters = 20.0f;
        moltenSampleOne.liquidMassFraction = 0.90f;
        moltenSampleOne.solidusTemperatureKelvin = 1'380.0f;
        moltenSampleOne.liquidusTemperatureKelvin = 2'050.0f;
        moltenSampleOne.meltPercolationThreshold = 0.40f;
        moltenSampleOne.hasNearbyMoltenFluid = true;
        SurfaceMaterialSample moltenSampleTwo = moltenSampleOne;
        double moltenElevationOne = 0.0;
        double moltenElevationTwo = 0.0;
        const bool appliedOne = render::world::applyChunkMagmaCrustToPlanetarySample(
            contextRunOne, explorer.up, 0.25, moltenSampleOne, moltenElevationOne);
        const bool appliedTwo = render::world::applyChunkMagmaCrustToPlanetarySample(
            contextRunTwo, explorer.up, 0.25, moltenSampleTwo, moltenElevationTwo);
        staticChunkCrustParity = isolatedDryUntouched && appliedOne && appliedTwo &&
                                 contextRunOne.worldCrustSeed == contextRunTwo.worldCrustSeed &&
                                 moltenElevationOne == moltenElevationTwo &&
                                 moltenSampleOne.surfaceTemperatureKelvin == moltenSampleTwo.surfaceTemperatureKelvin &&
                                 moltenSampleOne.matteAlbedoRgb == moltenSampleTwo.matteAlbedoRgb;
    }

    // 3d. Dual-contoured 8-archetype faceted rock boulders (daylight faceted shading, 1800 K hot ejecta, occlusion).
    const bool facetedBouldersPassed =
        verifyFacetedRockBouldersGpu(graphicsDevice, renderer, skyTextures, explorer, flatRelief, wallRelief, sunlitSky,
                                     *idleBaseline, *nightIdle, *wallIdle);

    // 4. Incremental GPU render budget for an active impact plume (< 0.5 ms target on warm shared target).
    const VolumetricPlumeInstance benchmarkPlume =
        makeTestPlume(explorer, 58.0, VolumetricPlumeKind::ImpactPlasmaAndCurtain, 0.35f, 4.5f, 9.0f, 18.0f, 2400.0f,
                      {0.26f, 0.24f, 0.21f});
    const SDL_GPUTextureCreateInfo benchmarkColorInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = 640U,
        .height = 360U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* benchmarkColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &benchmarkColorInfo);
    SDL_GPUTexture* benchmarkDepth = graphicsDevice.prepareDepthTarget(640U, 360U);
    if (benchmarkColor == nullptr || benchmarkDepth == nullptr) {
        if (benchmarkColor != nullptr) {
            SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkColor);
        }
        return false;
    }
    const auto measureBatch = [&](std::span<const VolumetricPlumeInstance> plumes) {
        return measureMeanFrameMilliseconds(graphicsDevice, renderer, skyTextures, benchmarkColor, benchmarkDepth,
                                            explorer, flatRelief, sunlitSky, plumes, 24);
    };
    const double idleFrameMs = measureBatch({});
    const double activeFrameMs = measureBatch(std::span{&benchmarkPlume, 1U});
    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkColor);
    const double incrementalPlumeMs = std::max(0.0, activeFrameMs - idleFrameMs);
    renderer.release();
    skyTextures.release();

    const bool passed = idleRepeatDiff == 0U && expiredDiff == 0U &&
                        nightPlasmaCenter.meanLuminance > nightIdleCenter.meanLuminance + 18.0 &&
                        nightPlasmaCenter.meanRed > nightPlasmaCenter.meanBlue &&
                        std::abs(dayDustCenter.meanLuminance - dayIdleCenter.meanLuminance) > 3.0 &&
                        wallOccludedCore.meanLuminance < wallIdleCore.meanLuminance + 4.0 && insideBoxFissureVisible &&
                        coldNightFissureZeroGlow && staticChunkCrustParity && facetedBouldersPassed &&
                        incrementalPlumeMs < 0.50;
    std::printf("  [volumetric-plume-gpu] idleDiff=%zu expiredDiff=%zu | nightPlasmaLum=%.1f->%.1f (R=%.1f B=%.1f) | "
                "dayDustLum=%.1f->%.1f | wallOccludedLum=%.1f->%.1f | insideFissureLum=%.1f->%.1f(cold=%.1f ok=%d) | "
                "chunkCrustParity=%d | gpuMs=(idle=%.3f active=%.3f delta=%.3f)\n",
                idleRepeatDiff, expiredDiff, nightIdleCenter.meanLuminance, nightPlasmaCenter.meanLuminance,
                nightPlasmaCenter.meanRed, nightPlasmaCenter.meanBlue, dayIdleCenter.meanLuminance,
                dayDustCenter.meanLuminance, wallIdleCore.meanLuminance, wallOccludedCore.meanLuminance,
                insideIdlePatch.meanLuminance, insideHotFissurePatch.meanLuminance,
                insideColdFissurePatch.meanLuminance, (insideBoxFissureVisible && coldNightFissureZeroGlow) ? 1 : 0,
                staticChunkCrustParity ? 1 : 0, idleFrameMs, activeFrameMs, incrementalPlumeMs);
    return passed;
}

} // namespace derivean::application::test

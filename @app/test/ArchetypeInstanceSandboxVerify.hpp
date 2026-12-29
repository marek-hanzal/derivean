#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <limits>
#include <string>
#include <thread>

namespace derivean::application::test {

struct SandboxInstanceCaptureSite {
    const char* name = "";
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double altitudeMeters = 10.0;
    double yawRadians = 0.4;
    double pitchRadians = -0.35;
    std::uint16_t expectedCategoryCode = 0U;
    bool findShallowShoreline = false;
    bool requireBiogenicCarbonate = false;
};

[[nodiscard]] inline glm::dvec3 locateSandboxTargetDirection(const engine::surfaceExplorer::SurfaceRelief& relief,
                                                             double planetRadiusMeters,
                                                             const SandboxInstanceCaptureSite& site,
                                                             double& resolvedYawOut) noexcept {
    resolvedYawOut = site.yawRadians;
    const auto directionCore =
        simulation::sphere::computeDirectionFromGeographicDegrees(site.latitudeDegrees, site.longitudeDegrees);
    glm::dvec3 bestDirection =
        glm::normalize(glm::dvec3{directionCore.coordinateX, directionCore.coordinateY, directionCore.coordinateZ});
    if (!site.findShallowShoreline || !relief.planetaryCells || !relief.planetaryCells->grid) {
        return bestDirection;
    }

    const auto& cells = *relief.planetaryCells;
    const auto& grid = *cells.grid;
    std::uint32_t probeHint = std::numeric_limits<std::uint32_t>::max();
    double bestScore = -1.0e9;

    // Binary-search coastal dry->wet Voronoi edges to land right on 0.6..1.8 m crystal-clear wading shallows.
    for (const auto& edge : grid.edges) {
        const float depthFirst =
            cells.hasAuthoritativeSurfaceWater ? cells.hydrosphere.cellWaterDepthMeters[edge.firstCellIndex] : 0.0f;
        const float depthSecond =
            cells.hasAuthoritativeSurfaceWater ? cells.hydrosphere.cellWaterDepthMeters[edge.secondCellIndex] : 0.0f;
        if ((depthFirst > 0.05f) == (depthSecond > 0.05f)) {
            continue;
        }
        const std::uint32_t dryIndex = depthFirst <= 0.05f ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t wetIndex = depthFirst <= 0.05f ? edge.secondCellIndex : edge.firstCellIndex;
        const auto& dryRaw = grid.cellDirections[dryIndex];
        const auto& wetRaw = grid.cellDirections[wetIndex];
        const glm::dvec3 dryUnit =
            glm::normalize(glm::dvec3{dryRaw.coordinateX, dryRaw.coordinateY, dryRaw.coordinateZ});
        const glm::dvec3 wetUnit =
            glm::normalize(glm::dvec3{wetRaw.coordinateX, wetRaw.coordinateY, wetRaw.coordinateZ});
        double lowFraction = 0.0;
        double highFraction = 1.0;
        for (int iteration = 0; iteration < 12; ++iteration) {
            const double middle = 0.5 * (lowFraction + highFraction);
            const glm::dvec3 probe = glm::normalize(glm::mix(dryUnit, wetUnit, middle));
            const auto probeContext = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
                relief, {probe.x, probe.y, probe.z}, planetRadiusMeters, probeHint, {});
            (probeContext.hasWater && probeContext.waterDepthMeters >= 1.1 ? highFraction : lowFraction) = middle;
        }
        const glm::dvec3 shorelinePoint = glm::normalize(glm::mix(dryUnit, wetUnit, highFraction));
        const auto context = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
            relief, {shorelinePoint.x, shorelinePoint.y, shorelinePoint.z}, planetRadiusMeters, probeHint, {});
        const auto weights = engine::terrainArchetypes::evaluateRegionalArchetype(context);
        if (weights.primaryIdentifier != engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean ||
            !context.hasWater || context.surfaceIceFraction > 0.05 || context.waterDepthMeters < 0.5 ||
            context.waterDepthMeters > 3.5 ||
            (context.biogenicCarbonateFraction > 0.35) != site.requireBiogenicCarbonate) {
            continue;
        }
        const double score = -std::abs(context.waterDepthMeters - 1.1);
        if (score > bestScore) {
            bestScore = score;
            bestDirection = shorelinePoint;
            // Frame camera looking along the coastline (tangent perpendicular to dry->wet gradient).
            glm::dvec3 eastAxis{};
            glm::dvec3 northAxis{};
            engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(shorelinePoint, eastAxis, northAxis);
            const glm::dvec3 seaward = glm::normalize(
                (wetUnit - shorelinePoint) - shorelinePoint * glm::dot(wetUnit - shorelinePoint, shorelinePoint));
            const glm::dvec3 alongCoast = glm::normalize(glm::cross(shorelinePoint, seaward));
            resolvedYawOut = std::atan2(glm::dot(alongCoast, eastAxis), glm::dot(alongCoast, northAxis));
        }
    }
    return bestDirection;
}

[[nodiscard]] inline bool verifySandboxPlanetArchetypeInstances(render::device::GraphicsDevice& graphicsDevice,
                                                                const std::filesystem::path& outputDirectory) {
    using namespace engine::planetRun;
    using namespace engine::sandboxPlanet;
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    Configuration configuration{};
    configuration.seed = defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = defaultSandboxSurfaceRefinements;
    configuration.stepCount = configuration.targetStep = defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = PlanetInitializationMode::SandboxShowcase;
    PlanetRun planetRun;
    if (!planetRun.start(configuration)) {
        return false;
    }
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    Status status{};
    while (std::chrono::steady_clock::now() < deadline && status.phase != Phase::paused &&
           status.phase != Phase::failed) {
        status = planetRun.read();
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    if (status.phase != Phase::paused || !status.snapshot) {
        return false;
    }
    const auto relief = prepareSurfaceRelief(*status.snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->grid) {
        return false;
    }
    const double planetRadiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    SpaceSkyTextures skyTextures{};
    PlanetSurfaceRenderer surfaceRenderer{};
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    SDL_GPUTexture* depthTarget = nullptr;
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice) ||
        (depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels)) == nullptr) {
        return false;
    }

    simulation::atmosphereState::PlanetAtmosphereState earthAtmosphere{};
    earthAtmosphere.surfacePressurePascals = 101'325.0;
    earthAtmosphere.nitrogenPartialPressurePascals = 78'084.0;
    earthAtmosphere.oxygenPartialPressurePascals = 20'946.0;
    earthAtmosphere.waterVaporPartialPressurePascals = 1'200.0;
    earthAtmosphere.carbonDioxidePartialPressurePascals = 40.0;
    earthAtmosphere.meanMolarMassKilogramsPerMole = 0.02896;
    earthAtmosphere.scaleHeightMeters = 8'400.0;
    earthAtmosphere.ozoneColumnDobsonUnits = 300.0;
    earthAtmosphere.steamSaturationFraction = 0.35;

    PlanetSurfaceDrawOptions drawOptions{
        .allowProgressiveChunkStreaming = false,
        .surfaceAtmosphericPressureScale = 1.0f,
        .atmosphericScaleHeightMeters = 8'400.0f,
        .atmosphericOptics = computeAtmosphericOpticalUniformsFromPlanet(earthAtmosphere, 9.81, 290.0),
        .exposureAdaptationDeltaSeconds = 0.0f,
        .depthTargetWidthPixels = widthPixels,
        .depthTargetHeightPixels = heightPixels,
    };
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    const std::array<SandboxInstanceCaptureSite, 3U> sites{{
        {"sandbox_magma_island_alt9m", 26.0, -72.0, 9.0, 0.55, -0.34, 1U, false, false},
        {"sandbox_coral_shoal_shoreline_alt6m", -26.0, 72.0, 6.0, 0.0, -0.46, 3U, true, true},
        {"sandbox_volcanic_shoreline_alt6m", 26.0, -67.0, 6.0, 0.0, -0.46, 2U, true, false},
    }};

    bool passed = true;
    for (const SandboxInstanceCaptureSite& site : sites) {
        SurfaceExplorer explorer{};
        double resolvedYaw = site.yawRadians;
        explorer.up = locateSandboxTargetDirection(*relief, planetRadiusMeters, site, resolvedYaw);
        glm::dvec3 eastAxis{};
        glm::dvec3 northAxis{};
        engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
        explorer.east = eastAxis;
        explorer.south = -northAxis;
        explorer.flying = true;
        explorer.altitudeMeters = site.altitudeMeters;
        explorer.yawRadians = resolvedYaw;
        explorer.pitchRadians = site.pitchRadians;
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);

        const glm::dvec3 forwardLocal = {std::sin(resolvedYaw), 0.0, -std::cos(resolvedYaw)};
        const glm::dvec3 sunLocal = site.findShallowShoreline
                                        ? glm::normalize(-forwardLocal * 0.45 + glm::dvec3{0.25, 0.85, 0.15})
                                        : glm::normalize(glm::dvec3{0.58, 0.56, -0.59});
        const glm::dvec3 sunWorld =
            glm::normalize(explorer.east * sunLocal.x + explorer.up * sunLocal.y + explorer.south * sunLocal.z);
        const SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunWorld);

        PresentedFrame::Surface image{nullptr, SDL_DestroySurface};
        for (int warmup = 0; warmup < 2; ++warmup) {
            image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                 [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                     return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                                 explorer, stream, planetRadiusMeters, aspectRatio,
                                                                 skyLayout, relief.get(), drawOptions);
                                 });
            surfaceRenderer.finishSubmission(static_cast<bool>(image));
        }

        const auto& instanceRenderer = surfaceRenderer.archetypeInstanceRenderer();
        const std::size_t visibleCount = instanceRenderer.cameraVisibleInstanceCount();
        const std::size_t categoryCount = instanceRenderer.categoryCameraInstanceCount(site.expectedCategoryCode);
        const double encodeMilliseconds = instanceRenderer.lastDrawEncodeMilliseconds();
        const double uploadMilliseconds = instanceRenderer.lastUploadMilliseconds();

        const std::filesystem::path outputPath = outputDirectory / (std::string(site.name) + ".png");
        const bool saved = image && SDL_SavePNG(image.get(), outputPath.string().c_str());
        const PatchColorStatistics groundStatistics =
            image ? measureSurfacePatchColor(*image, 128, 340, 1024, 320) : PatchColorStatistics{};
        const bool sitePassed = saved && visibleCount > 0U && categoryCount > 0U && encodeMilliseconds < 0.5 &&
                                groundStatistics.meanLuminance > 4.0;
        std::printf("[archetype-instances] site=%-36s saved=%s visible=%zu cat%u=%zu draws=%zu tris=%zu "
                    "upload=%.3fms drawEncode=%.3fms lum=%.1f pass=%d\n",
                    site.name, outputPath.string().c_str(), visibleCount, site.expectedCategoryCode, categoryCount,
                    instanceRenderer.activeDrawCallCount(), instanceRenderer.activeTriangleCount(), uploadMilliseconds,
                    encodeMilliseconds, groundStatistics.meanLuminance, sitePassed ? 1 : 0);
        passed &= sitePassed;
    }
    return passed;
}

} // namespace derivean::application::test

#pragma once

#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::application::test {

struct PatchColorStatistics {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double meanLuminance = 0.0;
};

[[nodiscard]] inline PatchColorStatistics measureSurfacePatchColor(const SDL_Surface& surface, int startX, int startY,
                                                                   int width, int height) {
    PatchColorStatistics statistics{};
    std::size_t sampleCount = 0U;
    const int endY = std::min(startY + height, surface.h);
    const int endX = std::min(startX + width, surface.w);
    for (int row = std::max(0, startY); row < endY; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = std::max(0, startX); column < endX; ++column) {
            const double red = static_cast<double>(pixels[column * 3 + 0]);
            const double green = static_cast<double>(pixels[column * 3 + 1]);
            const double blue = static_cast<double>(pixels[column * 3 + 2]);
            statistics.meanRed += red;
            statistics.meanGreen += green;
            statistics.meanBlue += blue;
            statistics.meanLuminance += 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            ++sampleCount;
        }
    }
    if (sampleCount > 0U) {
        const double inverseCount = 1.0 / static_cast<double>(sampleCount);
        statistics.meanRed *= inverseCount;
        statistics.meanGreen *= inverseCount;
        statistics.meanBlue *= inverseCount;
        statistics.meanLuminance *= inverseCount;
    }
    return statistics;
}

inline void savePhaseProofImage(const PresentedFrame::Surface& surface, const std::filesystem::path& proofDirectory,
                                const char* fileName, bool& passed) {
    if (!surface || proofDirectory.empty()) {
        return;
    }
    const auto outputPath = proofDirectory / fileName;
    if (!SDL_SavePNG(surface.get(), outputPath.string().c_str())) {
        std::fprintf(stderr, "[surface-lighting] Failed saving proof %s.\n", outputPath.string().c_str());
        passed = false;
        return;
    }
    std::printf("[surface-lighting] saved proof: %s\n", outputPath.string().c_str());
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer makeTestSurfaceExplorer(
    bool flying, double altitudeMeters, double yawRadians, double pitchRadians,
    glm::dvec2 chartMeters = {0.0, 0.0}) noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.east = {1.0, 0.0, 0.0};
    explorer.up = {0.0, 1.0, 0.0};
    explorer.south = {0.0, 0.0, 1.0};
    explorer.chartMeters = chartMeters;
    explorer.flying = flying;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchRadians;
    return explorer;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildSyntheticSurfaceRelief(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, double cellSpacingMeters,
    std::uint32_t gridSideCells, std::uint64_t revision,
    const std::function<void(double eastMeters, double southMeters, double& elevationMetersOut,
                             float& temperatureKelvinOut, glm::vec3& matteAlbedoOut)>& evaluateCell) {
    using namespace engine::surfaceExplorer;
    auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
    patch->centerDirectionUnit = explorer.up;
    patch->eastAxisUnit = explorer.east;
    patch->southAxisUnit = explorer.south;
    patch->planetRadiusMeters = planetRadiusMeters;
    patch->cellSpacingMeters = cellSpacingMeters;
    patch->gridSideCells = gridSideCells;
    patch->halfExtentMeters = 0.5 * static_cast<double>(gridSideCells) * cellSpacingMeters;
    patch->edgeBlendMarginMeters = 2.0 * cellSpacingMeters;
    patch->minimumNormalDot = std::cos((patch->halfExtentMeters * 1.6) / planetRadiusMeters);
    patch->ambientSkinTemperatureKelvin = 0.0;
    patch->patchRevision = revision;
    patch->hasActiveMobileFlow = true;

    const std::size_t cellCount = static_cast<std::size_t>(gridSideCells) * static_cast<std::size_t>(gridSideCells);
    patch->surfaceElevationMeters.resize(cellCount, 0.0);
    patch->temperatureKelvin.resize(cellCount, 260.0f);
    patch->liquidMassFraction.resize(cellCount, 0.0f);
    patch->mobileDepthMeters.resize(cellCount, 0.0f);
    patch->accretedBedThicknessMeters.resize(cellCount, 0.0f);
    patch->matteAlbedoRgb.resize(cellCount, glm::vec3{0.18f, 0.17f, 0.16f});

    double minimumElevationMeters = 1.0e9;
    double maximumElevationMeters = -1.0e9;
    for (std::uint32_t row = 0U; row < gridSideCells; ++row) {
        const double southMeters = (static_cast<double>(row) + 0.5) * cellSpacingMeters - patch->halfExtentMeters;
        for (std::uint32_t column = 0U; column < gridSideCells; ++column) {
            const double eastMeters = (static_cast<double>(column) + 0.5) * cellSpacingMeters - patch->halfExtentMeters;
            double elevationMeters = 0.0;
            float temperatureKelvin = 260.0f;
            glm::vec3 matteAlbedo{0.18f, 0.17f, 0.16f};
            evaluateCell(eastMeters, southMeters, elevationMeters, temperatureKelvin, matteAlbedo);
            const std::size_t index = static_cast<std::size_t>(row) * gridSideCells + column;
            patch->surfaceElevationMeters[index] = elevationMeters;
            patch->temperatureKelvin[index] = temperatureKelvin;
            patch->matteAlbedoRgb[index] = matteAlbedo;
            minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
        }
    }
    patch->minimumElevationMeters = minimumElevationMeters;
    patch->maximumElevationMeters = maximumElevationMeters;

    SurfaceRelief relief{};
    relief.reference.topLayer = 0;
    relief.localFlow = std::move(patch);
    relief.sourceRunIdentity = 1U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

[[nodiscard]] inline render::world::SpaceSkyLayout makeDirectionalSunSkyLayout(const glm::dvec3& sunDirectionUnit) {
    render::world::SpaceSkyLayout layout{};
    const glm::dvec3 normalized = glm::normalize(sunDirectionUnit);
    layout.sunDirectionAndIrradianceScale = glm::vec4{
        static_cast<float>(normalized.x), static_cast<float>(normalized.y), static_cast<float>(normalized.z), 1.0f};
    layout.solarDiscAndEclipseModes = glm::vec4{0.00465f, 0.0f, 0.0f, 0.0f};
    return layout;
}

[[nodiscard]] inline render::world::SpaceSkyLayout makeNightMoonSkyLayout(const glm::dvec3& moonDirectionUnit,
                                                                          const glm::dvec3& moonSunwardDirectionUnit,
                                                                          double moonDistanceMeters,
                                                                          float moonSolarScale = 1.0f) {
    render::world::SpaceSkyLayout layout = makeDirectionalSunSkyLayout({0.0, -1.0, 0.0});
    const glm::dvec3 normalizedMoon = glm::normalize(moonDirectionUnit);
    const glm::dvec3 normalizedSunward = glm::normalize(moonSunwardDirectionUnit);
    layout.moonDirectionAndAngularRadius =
        glm::vec4{static_cast<float>(normalizedMoon.x), static_cast<float>(normalizedMoon.y),
                  static_cast<float>(normalizedMoon.z), static_cast<float>(1'737'400.0 / moonDistanceMeters)};
    layout.moonSunwardDirectionAndIrradianceScale =
        glm::vec4{static_cast<float>(normalizedSunward.x), static_cast<float>(normalizedSunward.y),
                  static_cast<float>(normalizedSunward.z), moonSolarScale};
    layout.moonPrimeMeridianDirectionAndDistanceMeters =
        glm::vec4{1.0f, 0.0f, 0.0f, static_cast<float>(moonDistanceMeters)};
    return layout;
}

[[nodiscard]] inline PresentedFrame::Surface renderSyntheticSurfaceScene(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, bool daylightEnabled, std::uint32_t widthPixels = 320U,
    std::uint32_t heightPixels = 200U) {
    engine::surfaceExplorer::SurfaceChunkStream stream{};
    engine::surfaceExplorer::updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    render::world::PlanetSurfaceDrawOptions options{};
    options.daylightEnabled = daylightEnabled;
    options.exposureAdaptationDeltaSeconds = 0.0f;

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

} // namespace derivean::application::test

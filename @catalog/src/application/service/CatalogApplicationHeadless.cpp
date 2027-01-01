#include "application/service/CatalogApplication.hpp"

#include "image-export/fn/CatalogImageExport.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

namespace derivean::catalog {

int CatalogApplication::runHeadlessCapture(const CatalogRuntimeOptions& options) {
#if defined(__APPLE__)
    SDL_SetHint(SDL_HINT_MAC_BACKGROUND_APP, "1");
#endif
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[catalog-headless] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    lightingState_.clayGeometryMode = options.clayGeometryMode;
    referenceGridEnabled_ = options.referenceGridEnabledOverride.value_or(false);
    if (!initializeGraphicsAndSubsystems(nullptr, options.viewportWidthPixels, options.viewportHeightPixels, 1.0f,
                                         options)) {
        return 1;
    }

    std::vector<CatalogSpecimenKind> specimensToRender;
    if (options.singleSpecimenIdentifier) {
        const auto matched = findCatalogSpecimenByIdentifier(*options.singleSpecimenIdentifier);
        if (!matched) {
            std::fprintf(stderr, "[catalog-headless] Unknown specimen identifier: %s\n",
                         options.singleSpecimenIdentifier->c_str());
            shutdownSubsystems();
            return 1;
        }
        specimensToRender.push_back(*matched);
    } else if (options.captureOutputFilePath) {
        specimensToRender.push_back(activeSpecimen_);
    } else {
        for (const CatalogSpecimenDescriptor& descriptor : catalogSpecimenTable) {
            specimensToRender.push_back(descriptor.kind);
        }
    }

    std::fprintf(stdout, "[catalog-headless] Startup: %.1f ms (%ux%u, ui=%s, clay=%s, grid=%s)\n", startupMilliseconds_,
                 options.viewportWidthPixels, options.viewportHeightPixels, options.hideUserInterface ? "off" : "on",
                 options.clayGeometryMode ? "on" : "off", referenceGridEnabled_ ? "on" : "off");

    bool allPassed = true;
    double cumulativeFrameMilliseconds = 0.0;
    std::uint32_t cumulativeFrameCount = 0U;

    {
        // Destroy OffscreenColorTarget while GraphicsDevice is still alive so its texture releases cleanly.
        render::device::OffscreenColorTarget captureTarget;
        for (const CatalogSpecimenKind kind : specimensToRender) {
            const CatalogSpecimenDescriptor& descriptor = lookupCatalogSpecimen(kind);
            lightingState_.clayGeometryMode = options.clayGeometryMode;
            selectSpecimen(kind);
            applyRuntimeCameraAndLightingOverrides(options);

            const auto warmupStartClock = std::chrono::steady_clock::now();
            if (!renderToOffscreenFrame(captureTarget, options.viewportWidthPixels, options.viewportHeightPixels,
                                        options.hideUserInterface)) {
                std::fprintf(stderr, "[catalog-headless] Warm-up render failed for %s\n",
                             std::string(descriptor.identifier).c_str());
                allPassed = false;
                continue;
            }
            SDL_WaitForGPUIdle(graphicsDevice_.deviceHandle());
            const double warmupBakeMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - warmupStartClock).count();
            const bool bakedCacheOnSwitch = descriptor.isMacroLandscape
                                                ? macroLandscapeRenderer_.lastFrameBakedMacroCache()
                                                : turntableRenderer_.lastFrameBakedSpecimenVolume();
            const bool rendererCacheReady =
                descriptor.isMacroLandscape ? true : turntableRenderer_.proceduralPbrCacheReady();

            const std::uint32_t timedFrameCount = std::max(options.benchmarkFramesPerSpecimen, 1U);
            const auto benchmarkStartClock = std::chrono::steady_clock::now();
            for (std::uint32_t frameIndex = 0U; frameIndex < timedFrameCount; ++frameIndex) {
                if (!renderToOffscreenFrame(captureTarget, options.viewportWidthPixels, options.viewportHeightPixels,
                                            options.hideUserInterface)) {
                    allPassed = false;
                    break;
                }
            }
            SDL_WaitForGPUIdle(graphicsDevice_.deviceHandle());
            const double benchmarkMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - benchmarkStartClock)
                    .count();
            const double averageFrameMilliseconds = benchmarkMilliseconds / static_cast<double>(timedFrameCount);
            const double averageFramesPerSecond = 1000.0 / std::max(averageFrameMilliseconds, 0.01);
            cumulativeFrameMilliseconds += benchmarkMilliseconds;
            cumulativeFrameCount += timedFrameCount;

            if (!options.hideUserInterface) {
                userInterface_.updateTelemetry(averageFramesPerSecond, averageFrameMilliseconds, startupMilliseconds_);
                if (!renderToOffscreenFrame(captureTarget, options.viewportWidthPixels, options.viewportHeightPixels,
                                            false)) {
                    allPassed = false;
                    continue;
                }
                SDL_WaitForGPUIdle(graphicsDevice_.deviceHandle());
            }

            auto surface = captureTarget.downloadRgb24();
            if (!surface) {
                std::fprintf(stderr, "[catalog-headless] GPU readback failed for %s\n",
                             std::string(descriptor.identifier).c_str());
                allPassed = false;
                continue;
            }
            const CatalogImageVerificationMetrics metrics = analyzeCatalogSurfacePixels(*surface);
            const std::filesystem::path outputPath =
                options.captureOutputFilePath
                    ? *options.captureOutputFilePath
                    : (*options.renderAllOutputDirectory / (std::string(descriptor.identifier) + ".png"));
            std::string writeError;
            if (!writeCatalogSurfaceToPngFile(surface.get(), outputPath, writeError)) {
                std::fprintf(stderr, "[catalog-headless] PNG save failed for %s: %s\n",
                             std::string(descriptor.identifier).c_str(), writeError.c_str());
                allPassed = false;
                continue;
            }
            if (!metrics.passesNonBlankCheck || !rendererCacheReady) {
                allPassed = false;
            }
            const char* bakeModeLabel = descriptor.isMacroLandscape ? (bakedCacheOnSwitch ? "2048^2" : "cached")
                                                                    : (bakedCacheOnSwitch ? "192^3" : "direct");
            std::fprintf(
                stdout,
                "  %-26s | %6.2f ms/frame (%6.1f FPS) | bake=%5.1f ms (%s) | pbr=%d | lum=%.3f/%.3f | %s -> %s\n",
                std::string(descriptor.identifier).c_str(), averageFrameMilliseconds, averageFramesPerSecond,
                warmupBakeMilliseconds, bakeModeLabel, rendererCacheReady ? 1 : 0, metrics.meanLuminance,
                metrics.standardDeviationLuminance,
                (metrics.passesNonBlankCheck && rendererCacheReady) ? "PASS" : "FAIL", outputPath.string().c_str());
        }
    }

    const double overallAverageMilliseconds =
        cumulativeFrameCount > 0U ? (cumulativeFrameMilliseconds / static_cast<double>(cumulativeFrameCount)) : 0.0;
    const double overallFramesPerSecond =
        overallAverageMilliseconds > 0.0 ? (1000.0 / overallAverageMilliseconds) : 0.0;
    std::fprintf(stdout, "[catalog-headless] Summary: startup=%.1f ms | mean=%.2f ms/frame (%.1f FPS) | status=%s\n",
                 startupMilliseconds_, overallAverageMilliseconds, overallFramesPerSecond, allPassed ? "PASS" : "FAIL");

    shutdownSubsystems();
    return allPassed ? 0 : 1;
}

} // namespace derivean::catalog

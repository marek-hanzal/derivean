#include "service/CatalogApplication.hpp"

#include "constant/CatalogSpecimenTable.hpp"
#include "fn/CatalogImageExport.hpp"

#include <algorithm>
#include <cstdio>
#include <string>
#include <vector>

namespace derivean::application::catalog {

int CatalogApplication::runHeadlessRenderAll(const CatalogRuntimeOptions& options) {
#if defined(__APPLE__)
    SDL_SetHint(SDL_HINT_MAC_BACKGROUND_APP, "1");
#endif
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[catalog-headless] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    if (!initializeGraphicsAndSubsystems(nullptr, options.viewportWidthPixels, options.viewportHeightPixels, 1.0f,
                                         options.hideUserInterface)) {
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
    } else {
        for (const CatalogSpecimenDescriptor& descriptor : catalogSpecimenTable) {
            specimensToRender.push_back(descriptor.kind);
        }
    }

    std::fprintf(stdout, "[catalog-headless] Startup: %.1f ms (%ux%u, ui=%s)\n", startupMilliseconds_,
                 options.viewportWidthPixels, options.viewportHeightPixels, options.hideUserInterface ? "off" : "on");

    bool allPassed = true;
    double cumulativeFrameMilliseconds = 0.0;
    std::uint32_t cumulativeFrameCount = 0U;

    {
        // Destroy PresentedFrame while GraphicsDevice is still alive so its offscreen texture releases cleanly.
        PresentedFrame captureFrame;
        for (const CatalogSpecimenKind kind : specimensToRender) {
            const CatalogSpecimenDescriptor& descriptor = lookupCatalogSpecimen(kind);
            selectSpecimen(kind);

            if (!renderToOffscreenFrame(captureFrame, options.viewportWidthPixels, options.viewportHeightPixels,
                                        options.hideUserInterface)) {
                std::fprintf(stderr, "[catalog-headless] Warm-up render failed for %s\n",
                             std::string(descriptor.identifier).c_str());
                allPassed = false;
                continue;
            }
            SDL_WaitForGPUIdle(graphicsDevice_.deviceHandle());

            const std::uint32_t timedFrameCount = std::max(options.benchmarkFramesPerSpecimen, 1U);
            const auto benchmarkStartClock = std::chrono::steady_clock::now();
            for (std::uint32_t frameIndex = 0U; frameIndex < timedFrameCount; ++frameIndex) {
                if (!renderToOffscreenFrame(captureFrame, options.viewportWidthPixels, options.viewportHeightPixels,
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
                if (!renderToOffscreenFrame(captureFrame, options.viewportWidthPixels, options.viewportHeightPixels,
                                            false)) {
                    allPassed = false;
                    continue;
                }
                SDL_WaitForGPUIdle(graphicsDevice_.deviceHandle());
            }

            auto surface = captureFrame.download();
            if (!surface) {
                std::fprintf(stderr, "[catalog-headless] GPU readback failed for %s\n",
                             std::string(descriptor.identifier).c_str());
                allPassed = false;
                continue;
            }
            const CatalogImageVerificationMetrics metrics = analyzeCatalogSurfacePixels(*surface);
            const std::filesystem::path outputPath =
                *options.renderAllOutputDirectory / (std::string(descriptor.identifier) + ".png");
            std::string writeError;
            if (!writeCatalogSurfaceToPngFile(surface.get(), outputPath, writeError)) {
                std::fprintf(stderr, "[catalog-headless] PNG save failed for %s: %s\n",
                             std::string(descriptor.identifier).c_str(), writeError.c_str());
                allPassed = false;
                continue;
            }
            if (!metrics.passesNonBlankCheck) {
                allPassed = false;
            }
            std::fprintf(stdout, "  %-26s | %6.2f ms/frame (%6.1f FPS) | luminance mean=%.3f std=%.3f | %s -> %s\n",
                         std::string(descriptor.identifier).c_str(), averageFrameMilliseconds, averageFramesPerSecond,
                         metrics.meanLuminance, metrics.standardDeviationLuminance,
                         metrics.passesNonBlankCheck ? "PASS" : "FAIL", outputPath.string().c_str());
        }
    }

    if (options.benchmarkHotReload) {
        const CatalogShaderCompileOutcome reloadOutcome = shaderCompiler_.compileFromDisk(false);
        std::string pipelineError;
        const bool swapped = reloadOutcome.succeeded && turntableRenderer_.applyHotReload(reloadOutcome, pipelineError);
        if (swapped) {
            shaderCompiler_.commitCompiledTimestamps(reloadOutcome);
        }
        std::fprintf(stdout, "[catalog-headless] Hot-reload benchmark (Shade stage): %.1f ms | %s\n",
                     reloadOutcome.elapsedMilliseconds, swapped ? "PASS" : "FAIL");
        if (!swapped) {
            std::fprintf(stderr, "[catalog-headless] Hot-reload error: %s %s\n",
                         reloadOutcome.diagnosticMessage.c_str(), pipelineError.c_str());
            allPassed = false;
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

} // namespace derivean::application::catalog

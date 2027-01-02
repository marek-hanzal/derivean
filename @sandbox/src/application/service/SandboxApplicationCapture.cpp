#include "application/service/SandboxApplication.hpp"

#include "device/fn/AnalyzeSurfaceLuminance.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"
#include "mcp/fn/DescribeSandboxMcpState.hpp"

#include <algorithm>
#include <cstdio>
#include <format>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::sandbox {
namespace {

std::string encodeUtf8Path(const std::filesystem::path& filePath) {
    const auto utf8String = filePath.u8string();
    return {utf8String.begin(), utf8String.end()};
}

} // namespace

nlohmann::json SandboxApplication::captureMcpScreenshot(bool hideUserInterface) {
    if (!graphicsInitialized_) {
        if (!SDL_WasInit(SDL_INIT_VIDEO) && !SDL_InitSubSystem(SDL_INIT_VIDEO)) {
            std::fprintf(stderr, "[sandbox] Headless SDL video init failed: %s\n", SDL_GetError());
            return nullptr;
        }
        if (!initializeGraphicsAndSubsystems(nullptr, activeOptions_.viewportWidthPixels,
                                             activeOptions_.viewportHeightPixels, 1.0f, hideUserInterface)) {
            return nullptr;
        }
    }

    std::uint32_t widthPixels = 1U;
    std::uint32_t heightPixels = 1U;
    resolveActiveTargetPixelDimensions(widthPixels, heightPixels);
    if (!hideUserInterface && !userInterfaceInitialized_) {
        const float displayDensityScale =
            activeWindow_ != nullptr ? std::max(SDL_GetWindowPixelDensity(activeWindow_), 1.0f) : 1.0f;
        if (!initializeUserInterface(widthPixels, heightPixels, displayDensityScale)) {
            return nullptr;
        }
    }

    SDL_GPUTexture* colorTarget = offscreenTarget_.prepare(
        graphicsDevice_.deviceHandle(), graphicsDevice_.swapchainFormat(), widthPixels, heightPixels);
    if (colorTarget == nullptr) {
        return nullptr;
    }

    synchronizeInterface();
    constexpr int minimumWarmupFrames = 6;
    constexpr int maximumConvergenceFrames = 64;
    for (int frameIndex = 0; frameIndex < maximumConvergenceFrames; ++frameIndex) {
        if (!renderFrameToTexture(colorTarget, widthPixels, heightPixels, hideUserInterface, true)) {
            return nullptr;
        }
        if (frameIndex + 1 >= minimumWarmupFrames && !surfaceRenderer_.hasPendingProgressiveChunks()) {
            break;
        }
    }

    const auto surface = offscreenTarget_.downloadRgb24();
    if (!surface) {
        return nullptr;
    }
    const render::device::SurfaceLuminanceMetrics luminance = render::device::analyzeRgb24SurfaceLuminance(*surface);

    const std::filesystem::path outputPath =
        mcpServer_.privateDirectory() / std::format("sandbox-frame-{}.png", ++mcpScreenshotSequence_);
    std::string errorMessage;
    if (!render::device::writeSurfaceToPngFile(surface.get(), outputPath, &errorMessage)) {
        std::fprintf(stderr, "[sandbox] Screenshot export failed: %s\n", errorMessage.c_str());
        return nullptr;
    }

    constexpr std::size_t maximumRetainedScreenshots = 8U;
    archivedMcpScreenshots_.push_back(outputPath);
    std::error_code filesystemError;
    while (archivedMcpScreenshots_.size() > maximumRetainedScreenshots) {
        std::filesystem::remove(archivedMcpScreenshots_.front(), filesystemError);
        archivedMcpScreenshots_.pop_front();
    }

    const SDL_Rect stageViewport =
        userInterfaceInitialized_
            ? userInterface_.computeSurfaceViewportPixels(widthPixels, heightPixels, hideUserInterface)
            : SDL_Rect{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};
    const SandboxMcpTools snapshotTools = buildMcpTools(activeWindow_ == nullptr);
    nlohmann::json result = describeSandboxState(snapshotTools);
    result["path"] = encodeUtf8Path(outputPath);
    result["width"] = surface->w;
    result["height"] = surface->h;
    result["hideUserInterface"] = hideUserInterface;
    result["viewport"] = {
        {"x", stageViewport.x},
        {"y", stageViewport.y},
        {"width", stageViewport.w},
        {"height", stageViewport.h},
    };
    result["meanLuminance"] = luminance.meanLuminance;
    result["standardDeviationLuminance"] = luminance.standardDeviationLuminance;
    result["darkPixelFraction"] = luminance.darkPixelFraction;
    result["nonBlank"] = luminance.passesNonBlankCheck;
    return result;
}

} // namespace derivean::sandbox

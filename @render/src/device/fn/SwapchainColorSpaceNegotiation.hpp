#pragma once

#include "device/schema/DisplayHdrProperties.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/SwapchainColorSpaceCapabilities.hpp"
#include "device/schema/SwapchainColorSpaceConfiguration.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_properties.h>
#include <SDL3/SDL_video.h>
#include <algorithm>
#include <cmath>
#include <string_view>

namespace derivean::render::device {

// Windows scRGB reference white luminance (1.0 = 80 cd/m^2, IEC 61966-2-2 / SDL3
// SDL_PROP_WINDOW_SDR_WHITE_LEVEL_FLOAT).
inline constexpr float standardScrgbReferenceWhiteNits = 80.0f;
// Nominal diffuse SDR paper white for Apple EDR displays and fallback HDR10 reference (near ITU-R BT.2408 203 cd/m^2).
inline constexpr float defaultReferenceSdrPaperWhiteNits = 200.0f;
inline constexpr float minimumSdrPaperWhiteNits = 80.0f;
inline constexpr float maximumSdrPaperWhiteNits = 500.0f;
inline constexpr float minimumDisplayPeakLuminanceNits = 200.0f;
inline constexpr float maximumDisplayPeakLuminanceNits = 4000.0f;
inline constexpr float defaultFallbackHdrPeakLuminanceNits = 1000.0f;
inline constexpr float minimumActiveHdrHeadroomThreshold = 1.05f;
inline constexpr float maximumSafeHdrHeadroomLinear = 20.0f;

// Queries swapchain HDR composition capabilities via public SDL 3.4.22 SDL_GPU APIs (docs/credits.md).
[[nodiscard]] inline SwapchainColorSpaceCapabilities querySwapchainColorSpaceCapabilities(SDL_GPUDevice* gpuDevice,
                                                                                          SDL_Window* window) noexcept {
    SwapchainColorSpaceCapabilities capabilities{};
    if (gpuDevice == nullptr) {
        return capabilities;
    }
    const char* driverName = SDL_GetGPUDeviceDriver(gpuDevice);
    capabilities.isMetalBackend = (driverName != nullptr && std::string_view{driverName} == "metal");
    if (window == nullptr) {
        return capabilities;
    }
    capabilities.windowIsHidden = (SDL_GetWindowFlags(window) & SDL_WINDOW_HIDDEN) != 0U;
    capabilities.supportsStandardDynamicRange =
        SDL_WindowSupportsGPUSwapchainComposition(gpuDevice, window, SDL_GPU_SWAPCHAINCOMPOSITION_SDR);
    capabilities.supportsHdrExtendedLinear =
        SDL_WindowSupportsGPUSwapchainComposition(gpuDevice, window, SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR);
    capabilities.supportsHdr10St2084 =
        SDL_WindowSupportsGPUSwapchainComposition(gpuDevice, window, SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084);
    return capabilities;
}

// Queries live HDR capability, SDR paper-white level, and HDR headroom from SDL 3.4.22 display and window properties.
[[nodiscard]] inline DisplayHdrProperties queryWindowDisplayHdrProperties(SDL_Window* window) noexcept {
    DisplayHdrProperties properties{};
    if (window == nullptr) {
        return properties;
    }
    SDL_DisplayID displayIdentifier = SDL_GetDisplayForWindow(window);
    if (displayIdentifier == 0U) {
        displayIdentifier = SDL_GetPrimaryDisplay();
    }
    properties.displayIdentifier = displayIdentifier;
    if (displayIdentifier != 0U) {
        const SDL_PropertiesID displayProperties = SDL_GetDisplayProperties(displayIdentifier);
        if (displayProperties != 0U) {
            properties.displayHdrEnabled =
                SDL_GetBooleanProperty(displayProperties, SDL_PROP_DISPLAY_HDR_ENABLED_BOOLEAN, false);
            properties.detectedFromOperatingSystem = true;
        }
    }
    const SDL_PropertiesID windowProperties = SDL_GetWindowProperties(window);
    if (windowProperties != 0U) {
        properties.windowHdrEnabled =
            SDL_GetBooleanProperty(windowProperties, SDL_PROP_WINDOW_HDR_ENABLED_BOOLEAN, false);
        const float reportedSdrWhiteLevel =
            SDL_GetFloatProperty(windowProperties, SDL_PROP_WINDOW_SDR_WHITE_LEVEL_FLOAT, 1.0f);
        const float reportedHdrHeadroom =
            SDL_GetFloatProperty(windowProperties, SDL_PROP_WINDOW_HDR_HEADROOM_FLOAT, 1.0f);
        properties.sdrWhiteLevelLinear =
            (std::isfinite(reportedSdrWhiteLevel) && reportedSdrWhiteLevel > 0.0f) ? reportedSdrWhiteLevel : 1.0f;
        properties.hdrHeadroomLinear =
            (std::isfinite(reportedHdrHeadroom) && reportedHdrHeadroom >= 1.0f) ? reportedHdrHeadroom : 1.0f;
        properties.detectedFromOperatingSystem = true;
    }
    return properties;
}

[[nodiscard]] constexpr DisplayOutputMode resolveActiveDisplayOutputMode(
    SDL_GPUSwapchainComposition appliedComposition, SDL_GPUTextureFormat actualTextureFormat) noexcept {
    if (appliedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR &&
        actualTextureFormat == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT) {
        return DisplayOutputMode::AppleExtendedDynamicRange;
    }
    if (appliedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084 &&
        actualTextureFormat == SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM) {
        return DisplayOutputMode::Hdr10PqRec2020;
    }
    return DisplayOutputMode::StandardDynamicRange;
}

[[nodiscard]] inline bool displayPropertiesIndicateHdrCapability(const DisplayHdrProperties& properties) noexcept {
    return properties.displayHdrEnabled || properties.windowHdrEnabled ||
           (std::isfinite(properties.hdrHeadroomLinear) &&
            properties.hdrHeadroomLinear >= minimumActiveHdrHeadroomThreshold);
}

// Converts OS-reported white level and HDR headroom into clamped physical luminance bounds ([200, 4000] nits peak).
inline void resolveDisplayLuminanceBounds(const DisplayHdrProperties& properties, bool isMetalBackend, bool hdrActive,
                                          float& sdrPaperWhiteNitsOut, float& displayPeakLuminanceNitsOut,
                                          float& effectiveHdrHeadroomOut) noexcept {
    float sdrPaperWhiteNits = defaultReferenceSdrPaperWhiteNits;
    if (!isMetalBackend && properties.detectedFromOperatingSystem && std::isfinite(properties.sdrWhiteLevelLinear) &&
        properties.sdrWhiteLevelLinear >= 0.5f && properties.sdrWhiteLevelLinear <= 20.0f) {
        sdrPaperWhiteNits = std::clamp(properties.sdrWhiteLevelLinear * standardScrgbReferenceWhiteNits,
                                       minimumSdrPaperWhiteNits, maximumSdrPaperWhiteNits);
    }
    sdrPaperWhiteNitsOut = sdrPaperWhiteNits;

    if (!hdrActive) {
        effectiveHdrHeadroomOut = 1.0f;
        displayPeakLuminanceNitsOut =
            std::clamp(sdrPaperWhiteNits, minimumDisplayPeakLuminanceNits, maximumDisplayPeakLuminanceNits);
        return;
    }

    float peakLuminanceNits = defaultFallbackHdrPeakLuminanceNits;
    if (std::isfinite(properties.hdrHeadroomLinear) &&
        properties.hdrHeadroomLinear >= minimumActiveHdrHeadroomThreshold) {
        peakLuminanceNits = sdrPaperWhiteNits * properties.hdrHeadroomLinear;
    }
    displayPeakLuminanceNitsOut =
        std::clamp(peakLuminanceNits, minimumDisplayPeakLuminanceNits, maximumDisplayPeakLuminanceNits);
    effectiveHdrHeadroomOut =
        std::clamp(displayPeakLuminanceNitsOut / sdrPaperWhiteNitsOut, 1.0f, maximumSafeHdrHeadroomLinear);
}

// Pure swapchain HDR composition selector:
// - Apple Metal prefers HDR_EXTENDED_LINEAR (RGBA16F Apple EDR) when display and swapchain support HDR.
// - Windows Vulkan/D3D12 prefers HDR10_ST2084 (R10G10B10A2 Rec.2020 PQ), falling back to HDR_EXTENDED_LINEAR if needed.
// - Non-HDR displays, hidden test windows (unless explicitly allowed), and ForceSdr always fall back cleanly to SDR.
[[nodiscard]] inline SwapchainColorSpaceConfiguration selectSwapchainColorSpaceConfiguration(
    HighDynamicRangePreference preference, const SwapchainColorSpaceCapabilities& capabilities,
    const DisplayHdrProperties& displayProperties, bool allowHiddenWindowHighDynamicRange = false) noexcept {
    SwapchainColorSpaceConfiguration configuration{};
    configuration.preference = preference;
    configuration.displayHdrCapable = displayPropertiesIndicateHdrCapability(displayProperties);

    const bool allowHighDynamicRange = (preference == HighDynamicRangePreference::Automatic) &&
                                       configuration.displayHdrCapable &&
                                       (!capabilities.windowIsHidden || allowHiddenWindowHighDynamicRange);
    if (allowHighDynamicRange) {
        if (capabilities.isMetalBackend) {
            if (capabilities.supportsHdrExtendedLinear) {
                configuration.swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR;
                configuration.swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
                configuration.activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange;
            } else if (capabilities.supportsHdr10St2084) {
                configuration.swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084;
                configuration.swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM;
                configuration.activeOutputMode = DisplayOutputMode::Hdr10PqRec2020;
            }
        } else {
            if (capabilities.supportsHdr10St2084) {
                configuration.swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084;
                configuration.swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM;
                configuration.activeOutputMode = DisplayOutputMode::Hdr10PqRec2020;
            } else if (capabilities.supportsHdrExtendedLinear) {
                configuration.swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR;
                configuration.swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
                configuration.activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange;
            }
        }
    }

    const bool hdrActive = (configuration.activeOutputMode != DisplayOutputMode::StandardDynamicRange);
    resolveDisplayLuminanceBounds(displayProperties, capabilities.isMetalBackend, hdrActive,
                                  configuration.sdrPaperWhiteNits, configuration.displayPeakLuminanceNits,
                                  configuration.displayHdrHeadroom);
    return configuration;
}

} // namespace derivean::render::device

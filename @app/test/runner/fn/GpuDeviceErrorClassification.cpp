#include "runner/fn/GpuDeviceErrorClassification.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cctype>
#include <cstddef>

namespace derivean::application::test {
namespace {

std::string toLowercaseAscii(std::string_view input) {
    std::string lowercase;
    lowercase.reserve(input.size());
    for (const char character : input) {
        lowercase.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(character))));
    }
    return lowercase;
}

bool isAsciiAlphaNumeric(char character) {
    return std::isalnum(static_cast<unsigned char>(character)) != 0;
}

bool isAsciiDigit(char character) {
    return std::isdigit(static_cast<unsigned char>(character)) != 0;
}

bool hasDelimitedNumericCode(std::string_view lowercaseMessage, std::string_view expectedDigits) {
    constexpr std::string_view codePrefix = "code=";
    std::size_t searchPosition = 0U;
    while (searchPosition < lowercaseMessage.size()) {
        const std::size_t prefixPosition = lowercaseMessage.find(codePrefix, searchPosition);
        if (prefixPosition == std::string_view::npos) {
            return false;
        }
        const bool boundaryBefore =
            prefixPosition == 0U || !isAsciiAlphaNumeric(lowercaseMessage[prefixPosition - 1U]);
        std::size_t digitsStart = prefixPosition + codePrefix.size();
        while (digitsStart < lowercaseMessage.size() && lowercaseMessage[digitsStart] == ' ') {
            ++digitsStart;
        }
        const std::size_t digitsEnd = digitsStart + expectedDigits.size();
        if (boundaryBefore &&
            digitsEnd <= lowercaseMessage.size() &&
            lowercaseMessage.substr(digitsStart, expectedDigits.size()) == expectedDigits &&
            (digitsEnd == lowercaseMessage.size() || !isAsciiDigit(lowercaseMessage[digitsEnd]))) {
            return true;
        }
        searchPosition = prefixPosition + codePrefix.size();
    }
    return false;
}

// Unambiguous device-removal, device-lost, and revoked-access signatures from Microsoft DXGI_ERROR
// (0x887A0005..0x887A0007, 0x887A0020; docs/credits.md), Khronos Vulkan VkResult (VK_ERROR_DEVICE_LOST;
// docs/credits.md), Apple Metal MTLCommandBufferError (AccessRevoked = 4 / Blacklisted = 4,
// DeviceRemoved = 11; docs/credits.md), and SDL3 GPU invalid-device reporting.
// Per-command-buffer resource/memory errors (e.g. MTLCommandBufferErrorDomain invalidResource,
// outOfMemory, memoryless) are intentionally excluded so confirmGpuDeviceHealth verifies device health.
constexpr std::array<std::string_view, 22> unrecoverableGpuErrorTokens{{
    "dxgi_error_device_removed",
    "dxgi_error_device_hung",
    "dxgi_error_device_reset",
    "dxgi_error_driver_internal_error",
    "0x887a0005",
    "0x887a0006",
    "0x887a0007",
    "0x887a0020",
    "device instance has been suspended",
    "device removed",
    "device hung",
    "device reset",
    "vk_error_device_lost",
    "device lost",
    "invalid gpu device",
    "mtlcommandbuffererrordeviceremoved",
    "mtlcommandbuffererroraccessrevoked",
    "mtlcommandbuffererrorblacklisted",
    "kiogpucommandbuffercallbackerrordeviceremoved",
    "kiogpucommandbuffercallbackerrorsubmissionsignored",
    "kiogpucommandbuffercallbackerrorblacklisted",
    "access to this device has been revoked",
}};

bool isMetalDeviceLossOrRevokedAccess(std::string_view lowercaseMessage) {
    if (lowercaseMessage.find("mtlcommandbuffererror") == std::string_view::npos) {
        return false;
    }
    if (lowercaseMessage.find("deviceremoved") != std::string_view::npos ||
        lowercaseMessage.find("accessrevoked") != std::string_view::npos ||
        lowercaseMessage.find("blacklisted") != std::string_view::npos) {
        return true;
    }
    if (lowercaseMessage.find("mtlcommandbuffererrordomain") != std::string_view::npos) {
        // MTLCommandBufferErrorAccessRevoked = 4, MTLCommandBufferErrorDeviceRemoved = 11 (docs/credits.md).
        return hasDelimitedNumericCode(lowercaseMessage, "4") ||
            hasDelimitedNumericCode(lowercaseMessage, "11");
    }
    return false;
}

} // namespace

std::string readCurrentSdlError() {
    const char* currentError = SDL_GetError();
    if (currentError == nullptr || currentError[0] == '\0') {
        return {};
    }
    return std::string(currentError);
}

bool isUnrecoverableGpuErrorMessage(std::string_view errorMessage) {
    if (errorMessage.empty()) {
        return false;
    }
    const std::string lowercase = toLowercaseAscii(errorMessage);
    for (const std::string_view token : unrecoverableGpuErrorTokens) {
        if (lowercase.find(token) != std::string::npos) {
            return true;
        }
    }
    return isMetalDeviceLossOrRevokedAccess(lowercase);
}

std::string findFirstUnrecoverableObservedError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view sdlError
) {
    for (const std::string& loggedError : errorObserver.recordedGpuErrors()) {
        if (isUnrecoverableGpuErrorMessage(loggedError)) {
            return loggedError;
        }
    }
    if (isUnrecoverableGpuErrorMessage(sdlError)) {
        return std::string(sdlError);
    }
    return {};
}

std::string resolveObservedGpuError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view fallbackError
) {
    const std::string sdlError = readCurrentSdlError();
    const std::string fatalError = findFirstUnrecoverableObservedError(errorObserver, sdlError);
    if (!fatalError.empty()) {
        return fatalError;
    }
    const std::string loggedGpuError = errorObserver.firstGpuError();
    if (!loggedGpuError.empty()) {
        return loggedGpuError;
    }
    if (!sdlError.empty()) {
        return sdlError;
    }
    return std::string(fallbackError);
}

} // namespace derivean::application::test

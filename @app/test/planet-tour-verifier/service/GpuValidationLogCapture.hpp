#pragma once

#include <SDL3/SDL_log.h>
#include <cstddef>
#include <cstdio>
#include <mutex>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::application::planetTour {

// RAII SDL3 log interceptor that captures GPU/Vulkan/Metal/D3D12 validation errors and warnings while preserving
// the previously installed SDL log callback and priority upon destruction.
class GpuValidationLogCapture final {
  public:
    explicit GpuValidationLogCapture(bool installSdlHook = true) noexcept {
        if (installSdlHook) {
            previousGpuLogPriority_ = SDL_GetLogPriority(SDL_LOG_CATEGORY_GPU);
            SDL_GetLogOutputFunction(&previousCallback_, &previousUserdata_);
            SDL_SetLogPriority(SDL_LOG_CATEGORY_GPU, SDL_LOG_PRIORITY_WARN);
            SDL_SetLogOutputFunction(&handleSdlLogOutput, this);
            hookInstalled_ = true;
        }
    }

    ~GpuValidationLogCapture() {
        if (hookInstalled_) {
            SDL_SetLogOutputFunction(previousCallback_, previousUserdata_);
            SDL_SetLogPriority(SDL_LOG_CATEGORY_GPU, previousGpuLogPriority_);
            hookInstalled_ = false;
        }
    }

    GpuValidationLogCapture(const GpuValidationLogCapture&) = delete;
    GpuValidationLogCapture& operator=(const GpuValidationLogCapture&) = delete;

    [[nodiscard]] static bool isValidationFailureLog(int category, SDL_LogPriority priority) noexcept {
        if (priority >= SDL_LOG_PRIORITY_ERROR) {
            return true;
        }
        return priority >= SDL_LOG_PRIORITY_WARN &&
               (category == SDL_LOG_CATEGORY_GPU || category == SDL_LOG_CATEGORY_ASSERT);
    }

    void recordLogMessage(int category, SDL_LogPriority priority, const char* message) {
        const std::string_view safeMessage = message != nullptr ? std::string_view(message) : std::string_view{};
        if (isValidationFailureLog(category, priority)) {
            std::scoped_lock lock(mutex_);
            capturedErrors_.push_back(formatCapturedEntry(category, priority, safeMessage));
        }
    }

    [[nodiscard]] std::size_t errorCount() const {
        std::scoped_lock lock(mutex_);
        return capturedErrors_.size();
    }

    [[nodiscard]] std::vector<std::string> snapshotCapturedErrors() const {
        std::scoped_lock lock(mutex_);
        return capturedErrors_;
    }

  private:
    [[nodiscard]] static const char* priorityLabel(SDL_LogPriority priority) noexcept {
        switch (priority) {
        case SDL_LOG_PRIORITY_TRACE:
            return "TRACE";
        case SDL_LOG_PRIORITY_VERBOSE:
            return "VERBOSE";
        case SDL_LOG_PRIORITY_DEBUG:
            return "DEBUG";
        case SDL_LOG_PRIORITY_INFO:
            return "INFO";
        case SDL_LOG_PRIORITY_WARN:
            return "WARN";
        case SDL_LOG_PRIORITY_ERROR:
            return "ERROR";
        case SDL_LOG_PRIORITY_CRITICAL:
            return "CRITICAL";
        default:
            return "UNKNOWN";
        }
    }

    [[nodiscard]] static const char* categoryLabel(int category) noexcept {
        switch (category) {
        case SDL_LOG_CATEGORY_GPU:
            return "GPU";
        case SDL_LOG_CATEGORY_RENDER:
            return "RENDER";
        case SDL_LOG_CATEGORY_VIDEO:
            return "VIDEO";
        case SDL_LOG_CATEGORY_ASSERT:
            return "ASSERT";
        case SDL_LOG_CATEGORY_APPLICATION:
            return "APPLICATION";
        default:
            return "SDL";
        }
    }

    [[nodiscard]] static std::string formatCapturedEntry(int category, SDL_LogPriority priority,
                                                         std::string_view message) {
        std::string formatted = "[";
        formatted += categoryLabel(category);
        formatted += "/";
        formatted += priorityLabel(priority);
        formatted += "] ";
        formatted.append(message);
        return formatted;
    }

    static void SDLCALL handleSdlLogOutput(void* userdata, int category, SDL_LogPriority priority,
                                           const char* message) noexcept {
        try {
            auto* const self = static_cast<GpuValidationLogCapture*>(userdata);
            if (self == nullptr) {
                return;
            }
            self->recordLogMessage(category, priority, message);
            if (isValidationFailureLog(category, priority)) {
                std::fprintf(stderr, "[tour-verify-validation] %s\n", message != nullptr ? message : "");
            } else if (self->previousCallback_ != nullptr) {
                self->previousCallback_(self->previousUserdata_, category, priority, message);
            }
        } catch (...) {
            std::fprintf(stderr, "[tour-verify-validation] Exception suppressed while capturing SDL GPU log.\n");
        }
    }

    mutable std::mutex mutex_{};
    std::vector<std::string> capturedErrors_{};
    SDL_LogOutputFunction previousCallback_ = nullptr;
    void* previousUserdata_ = nullptr;
    SDL_LogPriority previousGpuLogPriority_ = SDL_LOG_PRIORITY_ERROR;
    bool hookInstalled_ = false;
};

} // namespace derivean::application::planetTour

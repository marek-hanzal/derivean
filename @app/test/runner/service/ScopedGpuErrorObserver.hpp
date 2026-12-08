#pragma once

#include <SDL3/SDL_log.h>
#include <string>
#include <vector>

namespace derivean::application::test {

// RAII observer for SDL_LOG_CATEGORY_GPU errors using SDL_SetLogOutputFunction
// (SDL3 log callback contract, docs/credits.md) so earliest and fatal GPU backend errors
// are preserved even if subsequent cleanup overwrites SDL_GetError().
class ScopedGpuErrorObserver {
public:
    explicit ScopedGpuErrorObserver(bool forwardToPrevious = true);
    ~ScopedGpuErrorObserver();

    ScopedGpuErrorObserver(const ScopedGpuErrorObserver&) = delete;
    ScopedGpuErrorObserver& operator=(const ScopedGpuErrorObserver&) = delete;

    [[nodiscard]] std::string firstGpuError() const;
    [[nodiscard]] std::vector<std::string> recordedGpuErrors() const;

private:
    static void SDLCALL handleSdlLogMessage(
        void* userData,
        int category,
        SDL_LogPriority priority,
        const char* message
    );

    bool forwardToPrevious_ = true;
    std::vector<std::string> recordedGpuErrors_;
};

} // namespace derivean::application::test

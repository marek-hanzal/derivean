#include "runner/service/ScopedGpuErrorObserver.hpp"

#include <SDL3/SDL_log.h>
#include <algorithm>
#include <cstddef>
#include <mutex>
#include <vector>

namespace derivean::application::test {
namespace {

struct ObserverRegistry {
    std::mutex lifecycleMutex;
    std::mutex callbackMutex;
    std::vector<ScopedGpuErrorObserver*> activeObservers;
    SDL_LogOutputFunction savedCallback = nullptr;
    void* savedUserData = nullptr;
    std::size_t installedCount = 0U;
};

ObserverRegistry& observerRegistry() {
    static ObserverRegistry registry;
    return registry;
}

} // namespace

ScopedGpuErrorObserver::ScopedGpuErrorObserver(bool forwardToPrevious)
    : forwardToPrevious_(forwardToPrevious) {
    ObserverRegistry& registry = observerRegistry();
    std::scoped_lock lifecycleLock(registry.lifecycleMutex);
    const bool needsInstall = registry.installedCount == 0U;
    SDL_LogOutputFunction previousCallback = nullptr;
    void* previousUserData = nullptr;
    if (needsInstall) {
        SDL_GetLogOutputFunction(&previousCallback, &previousUserData);
    }
    {
        std::scoped_lock callbackLock(registry.callbackMutex);
        if (needsInstall) {
            registry.savedCallback = previousCallback;
            registry.savedUserData = previousUserData;
        }
        registry.activeObservers.push_back(this);
    }
    ++registry.installedCount;
    if (needsInstall) {
        // Install outside callbackMutex to avoid lock-order inversion with SDL's internal log mutex.
        SDL_SetLogOutputFunction(&ScopedGpuErrorObserver::handleSdlLogMessage, nullptr);
    }
}

ScopedGpuErrorObserver::~ScopedGpuErrorObserver() {
    ObserverRegistry& registry = observerRegistry();
    std::scoped_lock lifecycleLock(registry.lifecycleMutex);
    const bool needsRestore = registry.installedCount == 1U;
    SDL_LogOutputFunction callbackToRestore = nullptr;
    void* userDataToRestore = nullptr;
    if (needsRestore) {
        std::scoped_lock callbackLock(registry.callbackMutex);
        callbackToRestore = registry.savedCallback;
        userDataToRestore = registry.savedUserData;
    }
    if (needsRestore) {
        // Restore outside callbackMutex so an in-flight SDL log call cannot deadlock against destruction.
        SDL_SetLogOutputFunction(callbackToRestore, userDataToRestore);
    }
    {
        std::scoped_lock callbackLock(registry.callbackMutex);
        const auto iterator = std::find(
            registry.activeObservers.begin(), registry.activeObservers.end(), this
        );
        if (iterator != registry.activeObservers.end()) {
            registry.activeObservers.erase(iterator);
        }
        if (needsRestore) {
            registry.savedCallback = nullptr;
            registry.savedUserData = nullptr;
        }
    }
    if (registry.installedCount > 0U) {
        --registry.installedCount;
    }
}

std::string ScopedGpuErrorObserver::firstGpuError() const {
    ObserverRegistry& registry = observerRegistry();
    std::scoped_lock callbackLock(registry.callbackMutex);
    return recordedGpuErrors_.empty() ? std::string{} : recordedGpuErrors_.front();
}

std::vector<std::string> ScopedGpuErrorObserver::recordedGpuErrors() const {
    ObserverRegistry& registry = observerRegistry();
    std::scoped_lock callbackLock(registry.callbackMutex);
    return recordedGpuErrors_;
}

void SDLCALL ScopedGpuErrorObserver::handleSdlLogMessage(
    void* /*userData*/,
    int category,
    SDL_LogPriority priority,
    const char* message
) {
    constexpr std::size_t maximumRecordedGpuErrors = 1024U;
    ObserverRegistry& registry = observerRegistry();
    SDL_LogOutputFunction forwardCallback = nullptr;
    void* forwardUserData = nullptr;
    {
        std::scoped_lock callbackLock(registry.callbackMutex);
        if (!registry.activeObservers.empty()) {
            ScopedGpuErrorObserver* const activeObserver = registry.activeObservers.back();
            if (category == SDL_LOG_CATEGORY_GPU &&
                priority >= SDL_LOG_PRIORITY_ERROR &&
                message != nullptr &&
                message[0] != '\0' &&
                activeObserver->recordedGpuErrors_.size() < maximumRecordedGpuErrors) {
                activeObserver->recordedGpuErrors_.emplace_back(message);
            }
            if (activeObserver->forwardToPrevious_) {
                forwardCallback = registry.savedCallback;
                forwardUserData = registry.savedUserData;
            }
        } else {
            forwardCallback = registry.savedCallback;
            forwardUserData = registry.savedUserData;
        }
    }
    if (forwardCallback != nullptr) {
        forwardCallback(forwardUserData, category, priority, message);
    }
}

} // namespace derivean::application::test

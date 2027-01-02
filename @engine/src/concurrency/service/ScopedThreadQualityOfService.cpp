#include "concurrency/service/ScopedThreadQualityOfService.hpp"

#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#if defined(__APPLE__)
#include <pthread.h>
#include <pthread/qos.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace derivean::engine::concurrency {

ScopedThreadQualityOfService::ScopedThreadQualityOfService(WorkloadQualityOfServiceClass workloadClass) noexcept
    : ScopedThreadQualityOfService(resolveThreadQualityOfService(workloadClass)) {
}

ScopedThreadQualityOfService::ScopedThreadQualityOfService(
    core::threading::ThreadQualityOfService qualityOfService) noexcept {
#if defined(__APPLE__)
    qos_class_t currentClass = QOS_CLASS_UNSPECIFIED;
    int relativePriority = 0;
    if (pthread_get_qos_class_np(pthread_self(), &currentClass, &relativePriority) == 0 &&
        currentClass != QOS_CLASS_UNSPECIFIED) {
        previousNativeClass_ = static_cast<std::uint32_t>(currentClass);
        previousNativePriority_ = relativePriority;
        hasSavedState_ = true;
    }
#elif defined(_WIN32)
    const int currentPriority = GetThreadPriority(GetCurrentThread());
    if (currentPriority != THREAD_PRIORITY_ERROR_RETURN) {
        previousNativePriority_ = currentPriority;
        hasSavedState_ = true;
    }
#endif
    core::threading::applyCurrentThreadQualityOfService(qualityOfService);
}

ScopedThreadQualityOfService::~ScopedThreadQualityOfService() noexcept {
    if (!hasSavedState_) {
        return;
    }
#if defined(__APPLE__)
    pthread_set_qos_class_self_np(static_cast<qos_class_t>(previousNativeClass_), previousNativePriority_);
#elif defined(_WIN32)
    HANDLE currentThread = GetCurrentThread();
    THREAD_POWER_THROTTLING_STATE throttlingState{};
    throttlingState.Version = THREAD_POWER_THROTTLING_CURRENT_VERSION;
    throttlingState.ControlMask = THREAD_POWER_THROTTLING_EXECUTION_SPEED;
    throttlingState.StateMask =
        previousNativePriority_ <= THREAD_PRIORITY_BELOW_NORMAL ? THREAD_POWER_THROTTLING_EXECUTION_SPEED : 0U;
    SetThreadInformation(currentThread, ThreadPowerThrottling, &throttlingState, sizeof(throttlingState));
    SetThreadPriority(currentThread, previousNativePriority_);
#endif
}

} // namespace derivean::engine::concurrency

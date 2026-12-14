#include "threading/fn/ApplyThreadQualityOfService.hpp"

#if defined(__APPLE__)
#include <pthread/qos.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace derivean::engine::threading {

void applyCurrentThreadQualityOfService(ThreadQualityOfService qualityOfService) noexcept {
#if defined(__APPLE__)
    if (qualityOfService == ThreadQualityOfService::PerformanceCore) {
        pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
    } else if (qualityOfService == ThreadQualityOfService::Utility) {
        pthread_set_qos_class_self_np(QOS_CLASS_UTILITY, 0);
    } else {
        pthread_set_qos_class_self_np(QOS_CLASS_BACKGROUND, 0);
    }
#elif defined(_WIN32)
    HANDLE currentThread = GetCurrentThread();
    THREAD_POWER_THROTTLING_STATE throttlingState{};
    throttlingState.Version = THREAD_POWER_THROTTLING_CURRENT_VERSION;
    throttlingState.ControlMask = THREAD_POWER_THROTTLING_EXECUTION_SPEED;
    if (qualityOfService == ThreadQualityOfService::PerformanceCore) {
        throttlingState.StateMask = 0;
        SetThreadInformation(currentThread, ThreadPowerThrottling, &throttlingState, sizeof(throttlingState));
        SetThreadPriority(currentThread, THREAD_PRIORITY_ABOVE_NORMAL);
    } else {
        throttlingState.StateMask = THREAD_POWER_THROTTLING_EXECUTION_SPEED;
        SetThreadInformation(currentThread, ThreadPowerThrottling, &throttlingState, sizeof(throttlingState));
        SetThreadPriority(currentThread, THREAD_PRIORITY_BELOW_NORMAL);
    }
#else
    (void)qualityOfService;
#endif
}

} // namespace derivean::engine::threading

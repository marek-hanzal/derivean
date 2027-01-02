#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"

#if defined(__APPLE__)
#include <pthread.h>
#include <pthread/qos.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace derivean::engine::concurrency {

std::optional<core::threading::ThreadQualityOfService> queryCurrentThreadQualityOfService() noexcept {
#if defined(__APPLE__)
    qos_class_t activeClass = QOS_CLASS_UNSPECIFIED;
    int relativePriority = 0;
    if (pthread_get_qos_class_np(pthread_self(), &activeClass, &relativePriority) != 0) {
        return std::nullopt;
    }
    if (activeClass == QOS_CLASS_USER_INTERACTIVE || activeClass == QOS_CLASS_USER_INITIATED) {
        return core::threading::ThreadQualityOfService::PerformanceCore;
    }
    if (activeClass == QOS_CLASS_UTILITY) {
        return core::threading::ThreadQualityOfService::Utility;
    }
    if (activeClass == QOS_CLASS_BACKGROUND) {
        return core::threading::ThreadQualityOfService::EfficiencyCore;
    }
    return std::nullopt;
#elif defined(_WIN32)
    const int priority = GetThreadPriority(GetCurrentThread());
    if (priority == THREAD_PRIORITY_ERROR_RETURN) {
        return std::nullopt;
    }
    if (priority >= THREAD_PRIORITY_ABOVE_NORMAL) {
        return core::threading::ThreadQualityOfService::PerformanceCore;
    }
    if (priority <= THREAD_PRIORITY_BELOW_NORMAL) {
        return core::threading::ThreadQualityOfService::EfficiencyCore;
    }
    return std::nullopt;
#else
    return std::nullopt;
#endif
}

} // namespace derivean::engine::concurrency

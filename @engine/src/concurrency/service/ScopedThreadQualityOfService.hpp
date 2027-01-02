#pragma once

#include "concurrency/schema/WorkloadQualityOfServiceClass.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"

#include <cstdint>

namespace derivean::engine::concurrency {

// RAII thread scheduling override that applies a target WorkloadQualityOfServiceClass on entry and restores the
// calling thread's prior OS QoS class on scope exit.
class ScopedThreadQualityOfService final {
  public:
    explicit ScopedThreadQualityOfService(WorkloadQualityOfServiceClass workloadClass) noexcept;
    explicit ScopedThreadQualityOfService(core::threading::ThreadQualityOfService qualityOfService) noexcept;
    ~ScopedThreadQualityOfService() noexcept;

    ScopedThreadQualityOfService(const ScopedThreadQualityOfService&) = delete;
    ScopedThreadQualityOfService& operator=(const ScopedThreadQualityOfService&) = delete;
    ScopedThreadQualityOfService(ScopedThreadQualityOfService&&) = delete;
    ScopedThreadQualityOfService& operator=(ScopedThreadQualityOfService&&) = delete;

  private:
    std::uint32_t previousNativeClass_ = 0U;
    int previousNativePriority_ = 0;
    bool hasSavedState_ = false;
};

} // namespace derivean::engine::concurrency

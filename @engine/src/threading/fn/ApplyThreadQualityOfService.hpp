#pragma once

#include "threading/schema/ThreadQualityOfService.hpp"

namespace derivean::engine::threading {

// Scheduler hints for the calling thread. Utility keeps progressive visible work below interactive
// work on macOS and uses the existing below-normal class on Windows.
void applyCurrentThreadQualityOfService(ThreadQualityOfService qualityOfService) noexcept;

} // namespace derivean::engine::threading

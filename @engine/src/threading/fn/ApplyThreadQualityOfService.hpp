#pragma once

#include "threading/schema/ThreadQualityOfService.hpp"

namespace derivean::engine::threading {

// Hints the native operating system scheduler to place the calling thread on Performance cores (P-cores)
// or Efficiency cores (E-cores) on Apple Silicon macOS and hybrid x64 Windows processors.
void applyCurrentThreadQualityOfService(ThreadQualityOfService qualityOfService) noexcept;

} // namespace derivean::engine::threading

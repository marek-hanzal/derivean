#pragma once

#include "threading/type/ThreadQualityOfService.hpp"

#include <cstdint>

namespace derivean::engine::threading {

[[nodiscard]] std::uint32_t preferredNativeWorkerCount(ThreadQualityOfService quality) noexcept;

} // namespace derivean::engine::threading

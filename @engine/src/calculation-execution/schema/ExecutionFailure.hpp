#pragma once
#include "calculation-execution/schema/Occurrence.hpp"
#include <string>

namespace derivean::engine::execution {
enum class ExecutionStatus { paused, committed };

struct ExecutionFailure {
    Occurrence occurrence;
    std::string reason;
};
} // namespace derivean::engine::execution

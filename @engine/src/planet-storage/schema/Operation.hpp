#pragma once
#include "planet-run/schema/Revision.hpp"
#include <optional>
#include <string>

namespace derivean::engine::planetStorage {
enum class OperationKind { save, load };
enum class OperationPhase { pending, succeeded, failed };

struct Operation {
    std::uint64_t number;
    OperationKind kind;
    OperationPhase phase;
    std::optional<planetRun::Revision> revision;
    std::string error;
};
} // namespace derivean::engine::planetStorage

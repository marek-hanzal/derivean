#pragma once
#include "planet-run/schema/Revision.hpp"
#include <cstddef>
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
    std::optional<std::size_t> byteCount = {};

    bool operator==(const Operation&) const = default;
};
} // namespace derivean::engine::planetStorage

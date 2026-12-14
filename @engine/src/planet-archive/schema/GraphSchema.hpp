#pragma once
#include <cstdint>

namespace derivean::engine::planetArchive {
struct GraphSchema {
    std::uint64_t identity;
    std::uint32_t version;

    bool operator==(const GraphSchema&) const = default;
};
} // namespace derivean::engine::planetArchive

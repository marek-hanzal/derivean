#pragma once
#include <cstddef>
#include <optional>
#include <string>

namespace derivean::simulation::hydrostatic {
struct GeometryError {
    std::string reason;
    // Zero-based index in the input shell sequence. Mesh-wide failures have no single owner.
    std::optional<std::size_t> layer{};
};
} // namespace derivean::simulation::hydrostatic

#include "matter/fn/CommitMatter.hpp"
#include <limits>

namespace derivean::simulation {
std::expected<void, std::string> commitMatter(world::MatterView& current,
                                              std::span<const world::MaterialPointInput> input,
                                              world::SpatialLayout layout) {
    const std::uint64_t previous = current ? current->fields->revision : 0;
    if (previous == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("matter revision exhausted");
    }
    auto candidate = world::makeMatterView(input, previous + 1, layout);
    if (!candidate) {
        return std::unexpected(candidate.error());
    }
    current = std::move(*candidate);
    return {};
}
} // namespace derivean::simulation

#include "matter/fn/CommitMatter.hpp"

#include <limits>
#include <utility>

namespace derivean::simulation {

std::expected<void, std::string> commitMatter(world::MatterView& current, world::MaterialFields candidate) {
    const std::uint64_t previous = current && current->fields ? current->fields->revision : 0U;
    if (previous == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("matter revision exhausted");
    }
    candidate.revision = previous + 1U;
    auto view = world::makeMatterView(std::move(candidate));
    if (!view) {
        return std::unexpected(std::move(view.error()));
    }
    current = std::move(*view);
    return {};
}

} // namespace derivean::simulation

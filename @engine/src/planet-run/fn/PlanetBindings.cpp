#include "planet-run/schema/PlanetBindings.hpp"
#include "refined-inventory/fn/BuildRefinedInventory.hpp"
#include <cmath>
#include <limits>

namespace derivean::engine::planetRun {
std::expected<void, std::string> PlanetBindings::validateFrame(const simulation::time::PhysicalInterval& interval,
                                                               const std::vector<execution::Activation>& roots) const {
    if (!(interval.durationSeconds > 0)) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (roots.size() != 1) {
        return std::unexpected("Planet step requires a single root activation");
    }
    return {};
}

std::expected<void, std::string> PlanetBindings::validateBase(const world::MatterView& base) const {
    if (!base || !base->fields || base->fields->extents.empty()) {
        return std::unexpected("Planet step requires nonempty committed matter");
    }
    if (base->fields->revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Matter revision exhausted");
    }
    return {};
}

std::expected<world::MatterView, std::string> PlanetBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (!base || !base->fields || !candidate || !candidate->fields) {
        return std::unexpected("Planet publication requires valid material endpoints");
    }
    auto fields = std::make_shared<world::MaterialFields>(*candidate->fields);
    fields->revision = base->fields->revision + 1;
    auto published = std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(fields), candidate->layout, candidate->entries});
    counts.copiedFieldBytes += world::fieldPayloadBytes(*published->fields);
    return published;
}
} // namespace derivean::engine::planetRun

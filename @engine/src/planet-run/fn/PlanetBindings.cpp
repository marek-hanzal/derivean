#include "planet-run/schema/PlanetBindings.hpp"
#include "matter/fn/MaterialFields.hpp"

#include <limits>
#include <utility>

namespace derivean::engine::planetRun {

std::expected<void, std::string> PlanetBindings::validateFrame(const simulation::time::PhysicalInterval& interval,
                                                               const std::vector<execution::Activation>& roots) const {
    if (!(interval.durationSeconds > simulation::time::ExactSeconds{0})) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (roots.size() != 1U) {
        return std::unexpected("Planet step requires a single root activation");
    }
    return {};
}

std::expected<void, std::string> PlanetBindings::validateBase(const world::MatterView& base) const {
    if (!base || !base->fields || world::cellCount(*base->fields) == 0U) {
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
    fields->revision = base->fields->revision + 1U;
    counts.copiedFieldBytes += world::cellCount(*fields) * sizeof(double) * 6U;
    return std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(fields), candidate->grid, candidate->surfaceBvh, candidate->reference});
}

} // namespace derivean::engine::planetRun

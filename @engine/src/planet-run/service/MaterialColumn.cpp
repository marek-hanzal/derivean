#include "planet-run/service/MaterialColumn.hpp"
#include "initial-mixing-material/fn/Material.hpp"
#include <stdexcept>

namespace derivean::engine::planetRun {
MaterialColumn::MaterialColumn(std::shared_ptr<const world::MaterialFields> fields, States states)
    : source(std::move(fields)), values(std::make_shared<const States>(std::move(states))) {
    if (!source) {
        throw std::invalid_argument("Missing S01 source for material states");
    }
    // S08 checks the occupied volume, density, energy, ordered keys and phase masses once on entry.
    if (auto verified = simulation::initialMixing::inventories(*source, *values); !verified) {
        throw std::invalid_argument("S04 material does not match S01. " + verified.error());
    }
}
} // namespace derivean::engine::planetRun

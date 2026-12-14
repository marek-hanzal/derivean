#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <memory>
#include <ranges>

namespace derivean::engine::planetRun {
// Copying a column always carries its immutable S01 source. Only a verified step can rebind it.
class MaterialColumn final : public std::ranges::view_interface<MaterialColumn> {
  public:
    using States = std::vector<simulation::thermodynamics::ThermodynamicState>;

    MaterialColumn(std::shared_ptr<const world::MaterialFields> fields, States states);

    [[nodiscard]] auto begin() const {
        return values->begin();
    }

    [[nodiscard]] auto end() const {
        return values->end();
    }

    [[nodiscard]] const auto& at(std::size_t point) const {
        return values->at(point);
    }

    [[nodiscard]] bool belongsTo(const std::shared_ptr<const world::MaterialFields>& fields) const {
        return values && source == fields;
    }

  private:
    friend struct PlanetModel;
    std::shared_ptr<const world::MaterialFields> source;
    std::shared_ptr<const States> values;
};
} // namespace derivean::engine::planetRun

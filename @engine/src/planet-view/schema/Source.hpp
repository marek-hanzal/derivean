#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include <span>
#include <utility>

namespace derivean::engine::planetView {
// Borrow material and mechanics from the same retained snapshot for the duration of a call.
struct Source {
    using MaterialStates = std::span<const simulation::thermodynamics::ThermodynamicState>;

    const world::MatterView matter;
    const MaterialStates material;
    const simulation::gravity::GravityMechanics& mechanics;
    world::SurfaceReference reference;

    Source(world::MatterView matterView, const planetRun::MaterialColumn& column,
           const simulation::gravity::GravityMechanics& gravity, world::SurfaceReference surface)
        : matter(std::move(matterView)),
          material(matter && column.belongsTo(matter->fields) ? MaterialStates{column} : MaterialStates{}),
          mechanics(gravity), reference(std::move(surface)), unboundMaterial(material.empty()) {
    }

    // A caller can omit S04. Raw states supplied for drawing alone carry no physical provenance.
    Source(world::MatterView matterView, MaterialStates drawingStates,
           const simulation::gravity::GravityMechanics& gravity, world::SurfaceReference surface)
        : matter(std::move(matterView)), material(drawingStates), mechanics(gravity), reference(std::move(surface)),
          unboundMaterial(!drawingStates.empty()) {
    }

    [[nodiscard]] bool hasCurrentMaterial() const {
        return !unboundMaterial && !material.empty();
    }

    [[nodiscard]] bool hasUnboundMaterial() const {
        return unboundMaterial;
    }

  private:
    bool unboundMaterial;
};
} // namespace derivean::engine::planetView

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
        : matter(std::move(matterView)), material(column), mechanics(gravity), reference(std::move(surface)),
          materialMatchesMatter(matter && column.belongsTo(matter->fields)) {
    }

    // A caller can omit S04. Raw states supplied for drawing alone carry no physical provenance.
    Source(world::MatterView matterView, MaterialStates drawingStates,
           const simulation::gravity::GravityMechanics& gravity, world::SurfaceReference surface)
        : matter(std::move(matterView)), material(drawingStates), mechanics(gravity), reference(std::move(surface)) {
    }

    [[nodiscard]] bool hasCurrentMaterial() const {
        return materialMatchesMatter;
    }

  private:
    bool materialMatchesMatter = false;
};
} // namespace derivean::engine::planetView

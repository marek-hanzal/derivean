#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-motion/schema/MotionReport.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include <concepts>
#include <optional>
#include <ranges>
#include <span>
#include <utility>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetView {
// Borrow material and mechanics from the same retained snapshot for the duration of a call.
struct Source {
    using MaterialStates = std::span<const simulation::thermodynamics::ThermodynamicState>;

    const world::MatterView matter;
    const MaterialStates material;
    const simulation::gravity::GravityMechanics& mechanics;
    world::SurfaceReference reference;

    explicit Source(const planetRun::Snapshot& snapshot);
    Source(const planetRun::Snapshot&&) = delete;

    [[nodiscard]] const simulation::motion::MotionReport* motion() const {
        return report;
    }

    [[nodiscard]] bool hasUnboundMotion() const {
        return unboundMotion;
    }

    [[nodiscard]] std::optional<std::uint64_t> runIdentity() const {
        return identity;
    }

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

    // A const span can implicitly bind to a temporary owning range.
    template <class Range>
        requires(std::convertible_to<Range, MaterialStates> && !std::ranges::borrowed_range<Range>)
    Source(world::MatterView, Range&&, const simulation::gravity::GravityMechanics&, world::SurfaceReference) = delete;

    [[nodiscard]] bool hasCurrentMaterial() const {
        return !unboundMaterial && !material.empty();
    }

    [[nodiscard]] bool hasUnboundMaterial() const {
        return unboundMaterial;
    }

  private:
    bool unboundMaterial;
    bool unboundMotion = false;
    const simulation::motion::MotionReport* report = nullptr;
    std::optional<std::uint64_t> identity{};
};
} // namespace derivean::engine::planetView

#pragma once
#include "planet-interval/schema/CommittedInterval.hpp"
#include "planet-motion/schema/MotionReport.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "seeded-planet/schema/Initialization.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include <optional>
#include <stdexcept>

namespace derivean::engine::planetRun {
// Every column follows the S01 point order of this exact sample.
struct Snapshot {
    std::uint64_t runIdentity;
    seededPlanet::Store::View sample;
    MaterialColumn material;
    simulation::gravity::GravityMechanics mechanics;
    std::vector<std::size_t> layerByPoint;
    world::SurfaceReference reference;
    std::uint32_t version;
    std::size_t initialPointCount;
    std::optional<planetInterval::CommittedInterval> lastInterval;
    // Instantaneous accelerations belong to this sample. Work and balance require a physical interval.
    std::shared_ptr<const simulation::motion::MotionReport> motion;

    [[nodiscard]] bool hasBoundMotion() const {
        return motion && sample && sample->matter && sample->matter->fields &&
               motionFields.lock() == sample->matter->fields && publishedMotion.lock() == motion;
    }

    // A new physical or clock-only boundary starts without a receipt from the preceding publication.
    Snapshot(const Snapshot& previous, seededPlanet::Store::View committed)
        : runIdentity(previous.runIdentity), sample(std::move(committed)), material(previous.material),
          mechanics(previous.mechanics), layerByPoint(previous.layerByPoint), reference(previous.reference),
          version(previous.version), initialPointCount(previous.initialPointCount) {
        if (previous.motion && !previous.hasBoundMotion()) {
            throw std::invalid_argument("Unrelated motion at the previous boundary");
        }
        if (previous.motion && sample && sample->matter == previous.sample->matter) {
            auto instant = std::make_shared<simulation::motion::MotionReport>();
            instant->acceleration = previous.motion->acceleration;
            motion = std::move(instant);
            publishedMotion = motion;
        }
    }

    Snapshot(std::uint64_t identity, seededPlanet::Store::View committed, MaterialColumn::States states,
             simulation::gravity::GravityMechanics gravity, std::vector<std::size_t> layers,
             world::SurfaceReference surface, std::uint32_t mixingVersion = simulation::initialMixing::algorithmVersion,
             std::optional<std::size_t> startingPoints = std::nullopt,
             std::shared_ptr<const simulation::motion::MotionReport> report = {})
        : runIdentity(identity), sample(std::move(committed)),
          material(sample && sample->matter ? sample->matter->fields : nullptr, std::move(states)),
          mechanics(std::move(gravity)), layerByPoint(std::move(layers)), reference(std::move(surface)),
          version(mixingVersion), initialPointCount(startingPoints.value_or(material.size())),
          motion(std::move(report)) {
    }

  private:
    // Copies must keep the original pairing even if either public column is replaced.
    std::weak_ptr<const world::MaterialFields> motionFields =
        sample && sample->matter ? sample->matter->fields : nullptr;
    std::weak_ptr<const simulation::motion::MotionReport> publishedMotion = motion;
};
} // namespace derivean::engine::planetRun

#pragma once
#include "GravityControl.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "matter/fn/MaterialFields.hpp"
#include <variant>

namespace derivean::engine::test::gravityControl {
using State = execution::WorkingState<std::monostate>;

struct Request {
    std::size_t firstPoint = 0;
    world::Vector3Double positionMeters = spheres::probeMeters;
    bool repeat = false;
    bool corruptProjection = false;
};

struct Observations {
    std::vector<std::weak_ptr<const simulation::gravity::GravityField>> trials;
    std::vector<simulation::gravity::GravitySample> readings;
    std::vector<double> energiesJoules;
    std::vector<world::Vector3Double> forcesNewtons;
};

struct Bindings {
    std::uint64_t revision;
    Request request;
    Observations& observations;
    // Projection and joint validation are serial. Only the current S03 result keeps the source alive.
    mutable std::weak_ptr<const simulation::gravity::GravityField> projected{};

    template <class Input>
    std::expected<Input, std::string> read(std::type_identity<Input>, const State& state,
                                           const execution::Occurrence& occurrence) const {
        if constexpr (std::same_as<Input, Initial>) {
            auto initial = world::assembleMaterialFields(state.points, revision);
            if (!initial) {
                return std::unexpected(initial.error());
            }
            return Initial{std::move(*initial)};
        } else if constexpr (std::same_as<Input, Turn>) {
            return Turn{{request.firstPoint, interval::bindPosition(occurrence.interval, {1, 1}).value()}};
        } else if constexpr (std::same_as<Input, binding::ProbePosition>) {
            return binding::ProbePosition{request.positionMeters};
        } else {
            static_assert(std::same_as<Input, Instruction>);
            if (request.repeat && occurrence.iteration == 1) {
                return Instruction{{CalculationAction::repeat}};
            }
            return Instruction{};
        }
    }

    void observe(const binding::WorkingField& field, const execution::Occurrence&) const {
        if (field.value) {
            observations.trials.emplace_back(field.value);
        }
    }

    void observe(const binding::Mechanics& result, const execution::Occurrence&) const {
        if (result.value) {
            observations.energiesJoules.push_back(result.value->potentialEnergyJoules);
        }
    }

    void observe(const ReceivedForce& force, const execution::Occurrence&) const {
        observations.forcesNewtons.push_back(force.value);
    }

    void observe(const Observed& reading, const execution::Occurrence& occurrence) const {
        if (occurrence.area != 0 || occurrence.arrivals.size() != 1) {
            throw std::runtime_error("gravity receiver ran without a wake on the negative sphere");
        }
        observations.readings.push_back(reading.value.value());
    }

    std::expected<void, std::string> apply(const auto& output, State& candidate, const execution::Occurrence&) const {
        using Output = std::remove_cvref_t<decltype(output)>;
        if constexpr (std::same_as<Output, binding::Sources>) {
            for (std::size_t point = 0; point < candidate.points.size(); ++point) {
                candidate.points[point].extent = output.value->extents.at(point);
            }
        } else if constexpr (std::same_as<Output, binding::WorkingField>) {
            projected = output.value;
        } else if constexpr (std::same_as<Output, Observed>) {
            if (request.corruptProjection) {
                candidate.points.back().extent.cornersMeters.front().coordinateZ += 1;
            }
        }
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& candidate) const {
        if (auto result = binding::validateProjection(projected.lock(), candidate.points); !result) {
            return result;
        }
        for (std::size_t point = 0; point < before.points.size(); ++point) {
            const auto& original = before.points[point];
            const auto& moved = candidate.points.at(point);
            if (moved.components != original.components ||
                moved.internalEnergyJoules != original.internalEnergyJoules ||
                moved.momentumKilogramMetersPerSecond != original.momentumKilogramMetersPerSecond) {
                return std::unexpected("turn changed inventory at point " + std::to_string(point));
            }
        }
        return {};
    }
};
} // namespace derivean::engine::test::gravityControl

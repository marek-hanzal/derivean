#pragma once

#include "calculation-execution/service/SampleStore.hpp"
#include "interaction-neighborhood/schema/InteractionNeighborhood.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include <array>
#include <concepts>
#include <cstddef>
#include <expected>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace derivean::engine::test::interaction::executionControl {
using Store = execution::SampleStore<simulation::time::SampleTime, std::vector<std::byte>>;

inline constexpr world::SpaceBox wholePair{{0, 0, -1}, {2, 1, 1}};
inline constexpr std::array neighborhoodQueries{
    simulation::InteractionNeighborhoodQuery{0, {}, 3, wholePair},
    simulation::InteractionNeighborhoodQuery{1, {}, 3, wholePair},
    simulation::InteractionNeighborhoodQuery{0, {}, 4, wholePair},
    simulation::InteractionNeighborhoodQuery{0, {}, 3, wholePair},
    simulation::InteractionNeighborhoodQuery{1, {}, 3, wholePair},
};

inline void require(bool condition, std::string_view diagnostic) {
    if (!condition) {
        throw std::runtime_error(std::string{diagnostic});
    }
}

template <class Value, class Error> Value checked(std::expected<Value, Error> result, std::string_view diagnostic) {
    if (!result) {
        if constexpr (std::same_as<Error, std::string>) {
            throw std::runtime_error(std::string{diagnostic} + ": " + result.error());
        }
        throw std::runtime_error(std::string{diagnostic});
    }
    return std::move(*result);
}

[[nodiscard]] simulation::transfer::RefinementFlux energyFlux(const simulation::InteractionNeighborhood& neighborhood,
                                                              std::uint32_t neighbor,
                                                              const simulation::interval::Interval& frame,
                                                              double rateJoulesPerSquareMeterSecond);
[[nodiscard]] Store::Sample initialSample(simulation::time::TimeMode mode);
[[nodiscard]] std::vector<std::byte> archiveSample(const Store::Sample& sample);
[[nodiscard]] Store::Sample restoreSample(std::span<const std::byte> bytes);
} // namespace derivean::engine::test::interaction::executionControl

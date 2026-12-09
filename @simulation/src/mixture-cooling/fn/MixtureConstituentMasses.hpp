#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"

#include <array>

namespace derivean::simulation::mixtureCooling {

template <std::size_t count>
[[nodiscard]] constexpr std::array<double, count> mixtureConstituentMasses(
    const std::array<MixtureConstituent, count>& constituents
) noexcept {
    std::array<double, count> masses{};
    for (std::size_t index = 0; index < count; ++index) {
        masses[index] = constituents[index].massKilograms;
    }
    return masses;
}

} // namespace derivean::simulation::mixtureCooling

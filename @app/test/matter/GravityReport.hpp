#pragma once
#include "ThermalViews.hpp"
#include <expected>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::application::test::gravity {
// A fixed, brighter test light reveals the Fe facets against the emission at 2100 K.
inline constexpr render::ThermalLighting gravityLighting{sampleLighting.emissivity, 2400, sampleLighting.towardLight,
                                                         sampleLighting.halfResponseWattsPerSquareMeterSteradian};

template <typename Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}
} // namespace derivean::application::test::gravity

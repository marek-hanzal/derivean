#pragma once

#include "impact/schema/HeatingMoments.hpp"
#include "math/schema/Vector3Double.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::impact {

[[nodiscard]] std::optional<HeatingMoments> polygonMoments(std::span<const math::Vector3Double> corners,
                                                           const math::Vector3Double& normalIntegral, double solidAngle,
                                                           const math::Vector3Double& heatingAxis) noexcept;

[[nodiscard]] std::optional<HeatingMoments> shellHeating(double angleRadians, double innerRadiusFraction,
                                                         double outerRadiusFraction) noexcept;

[[nodiscard]] constexpr double heatingWeight(const HeatingMoments& shell, const HeatingMoments& polygon) noexcept {
    return shell.constant * polygon.constant + shell.linear * polygon.linear + shell.quadratic * polygon.quadratic;
}

} // namespace derivean::simulation::impact

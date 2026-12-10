#pragma once

#include "crust-evolution/schema/CrustBoundaryRole.hpp"

#include <string_view>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] constexpr std::string_view crustBoundaryRoleName(CrustBoundaryRole role) noexcept {
    switch (role) {
    case CrustBoundaryRole::Interior:
        return "interior";
    case CrustBoundaryRole::DivergentRidge:
        return "divergent_ridge";
    case CrustBoundaryRole::ContinentalRift:
        return "continental_rift";
    case CrustBoundaryRole::OceanicSubduction:
        return "oceanic_subduction";
    case CrustBoundaryRole::ContinentalCollision:
        return "continental_collision";
    case CrustBoundaryRole::TransformFault:
        return "transform_fault";
    case CrustBoundaryRole::StationarySuture:
        return "stationary_suture";
    }
    return "interior";
}

[[nodiscard]] constexpr bool isDivergentCrustBoundary(CrustBoundaryRole role) noexcept {
    return role == CrustBoundaryRole::DivergentRidge || role == CrustBoundaryRole::ContinentalRift;
}

[[nodiscard]] constexpr bool isConvergentCrustBoundary(CrustBoundaryRole role) noexcept {
    return role == CrustBoundaryRole::OceanicSubduction || role == CrustBoundaryRole::ContinentalCollision;
}

} // namespace derivean::simulation::crustEvolution

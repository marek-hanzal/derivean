#pragma once

#include "brittle-bond/schema/BrittleBondResponse.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

struct LidBondReading {
    std::optional<brittleBond::BrittleBondResponse> contact;
    std::optional<double> fractureAgeSeconds;
    double sampleAgeSeconds = 0.0;
    std::optional<double> openingMeters;
};

} // namespace derivean::simulation::postImpact

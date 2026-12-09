#pragma once

#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"

#include <optional>

namespace derivean::application::freeSurfaceThermalOnset {

struct FreeSurfaceThermalOnsetHistory {
    bool hasConnectedSkin = false;
    std::optional<simulation::thermalFractureOnset::ThermalFractureOnset> lowerStrengthOnset;
    std::optional<simulation::thermalFractureOnset::ThermalFractureOnset> upperStrengthOnset;
};

} // namespace derivean::application::freeSurfaceThermalOnset

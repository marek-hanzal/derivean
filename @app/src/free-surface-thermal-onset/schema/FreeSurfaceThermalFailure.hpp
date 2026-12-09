#pragma once

#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"
#include "thermal-fracture-release/schema/ThermalFractureRelease.hpp"

namespace derivean::application::freeSurfaceThermalOnset {

struct FreeSurfaceThermalFailure {
    simulation::thermalFractureOnset::ThermalFractureOnset onset;
    simulation::thermalFractureRelease::ThermalFractureRelease release;
};

} // namespace derivean::application::freeSurfaceThermalOnset

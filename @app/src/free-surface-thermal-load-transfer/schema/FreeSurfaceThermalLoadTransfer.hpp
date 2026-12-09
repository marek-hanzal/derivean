#pragma once

#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"
#include "thermal-load-transfer/schema/ThermalLoadTransfer.hpp"

namespace derivean::application::freeSurfaceThermalLoadTransfer {

struct FreeSurfaceThermalLoadTransfer {
    simulation::thermalFractureOnset::ThermalFractureOnset onset;
    simulation::thermalLoadTransfer::ThermalLoadTransfer transfer;
};

} // namespace derivean::application::freeSurfaceThermalLoadTransfer

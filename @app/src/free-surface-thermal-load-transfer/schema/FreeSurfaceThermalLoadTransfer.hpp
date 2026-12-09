#pragma once

#include "crack-bridge-tension/schema/CrackBridgeTension.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "thermal-fracture-onset/schema/ThermalFractureOnset.hpp"
#include "thermal-load-transfer/schema/ThermalLoadTransfer.hpp"

#include <optional>

namespace derivean::application::freeSurfaceThermalLoadTransfer {

struct FreeSurfaceThermalLoadTransfer {
    simulation::thermalFractureOnset::ThermalFractureOnset onset;
    simulation::thermalLoadTransfer::ThermalLoadTransfer transfer;
    std::optional<simulation::crackBridgeTension::CrackBridgeTension> annealedBridgeTrial;
    std::optional<freeSurfaceCrackFill::FreeSurfaceCrackFill> fillTrial;
};

} // namespace derivean::application::freeSurfaceThermalLoadTransfer

#pragma once

#include "crustal-tectonics/schema/CrustalTectonicsResult.hpp"
#include "radial-mechanics/schema/RadialMechanicsLedger.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"

namespace derivean::simulation::planetEvolution {

struct PlanetStepResult {
    // Carry one coupled inventory. Surface flow and final cooling update its matter and recovered
    // states in place. The embedded ledger still describes the tectonics phase only.
    crustalTectonics::CrustalTectonicsResult planet;
    std::vector<double> columnSkinTemperaturesKelvin;
    radialMechanics::RadialMechanicsLedger radialLedger;
    thermalEvolution::ThermalEnergyLedger firstHalfThermalLedger;
    surfaceFlow::SurfaceFlowLedger surfaceFlowLedger;
    thermalEvolution::ThermalEnergyLedger secondHalfThermalLedger;
};

} // namespace derivean::simulation::planetEvolution

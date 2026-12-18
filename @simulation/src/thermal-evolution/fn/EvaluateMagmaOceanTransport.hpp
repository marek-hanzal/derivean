#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermal-evolution/schema/CellThermalProperties.hpp"
#include "thermal-evolution/schema/ConductanceNetwork.hpp"
#include "thermal-evolution/schema/MagmaOceanRadialInterface.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::simulation::thermalEvolution {

// Evaluated upward super-adiabatic magma-ocean convective power [W] and exact nonnegative analytical temperature
// derivatives across one radial interface.
struct MagmaOceanInterfaceFlux {
    double upwardPowerWatts = 0.0;
    double lowerTemperatureSlopeWattsPerKelvin = 0.0;
    double upperTemperatureSlopeWattsPerKelvin = 0.0;
};

// Populates direct-indexed [columnIndex * radialLayerCount + upperLayerIndex] radial super-adiabatic turbulent
// magma-ocean convective interfaces (Priestley 1959; Solomatov 2000 Eq. 11; Lebrun et al. 2013 Eq. 4) on network,
// respecting exact EOS isentropes, Costa et al. (2009) rheological lock-up, and Tackley (2000) chemical barriers.
void populateMagmaOceanRadialInterfaces(const world::MaterialFields& fields,
                                        std::span<const thermodynamics::ThermodynamicState> states,
                                        std::span<const thermodynamics::ComponentLaw> laws,
                                        std::span<const CellThermalProperties> cellProperties,
                                        ConductanceNetwork& network, core::WorkQueue* workQueue = nullptr);

// Evaluates exact C^1 upward super-adiabatic turbulent magma-ocean power [W] and analytical slopes wrt T_lower and
// T_upper across a single radial interface; returns exact zero whenever sub-adiabatic or solid below lock-up.
[[nodiscard]] MagmaOceanInterfaceFlux evaluateMagmaOceanInterfaceFlux(const MagmaOceanRadialInterface& interfaceData,
                                                                      double lowerTemperatureKelvin,
                                                                      double lowerLiquidFraction,
                                                                      double lowerLiquidFractionDerivativePerKelvin,
                                                                      double upperTemperatureKelvin) noexcept;

} // namespace derivean::simulation::thermalEvolution

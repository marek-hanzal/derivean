#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

struct CellThermalTransportProfiles {
    std::vector<double> thermalExpansionsPerKelvin;
    std::vector<double> thermalDiffusivitiesSquareMetersPerSecond;
};

// Computes radial shell masses and enclosed cumulative masses below each shell.
void computeEnclosedRadialShellMasses(const world::MaterialFields& fields, std::vector<double>& shellMassesOut,
                                      std::vector<double>& enclosedMassBelowLayerOut);

// Populates enclosed-mass gravity, volume-weighted shell-mean density and temperature,
// thermal-compositional radial buoyancy forces (Anelastic Liquid Approximation), and
// data-driven creeping shear viscosities from MaterialEquationOfState and @simulation/src/rheology/.
[[nodiscard]] std::expected<void, std::string> populateCellBuoyancyAndRheology(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const MantleConvectionConfiguration& configuration,
    ConvectionNetwork& network, core::WorkQueue* workQueue = nullptr);

// Computes per-cell volume-weighted thermal expansion and diffusivity from data-driven equations of state.
[[nodiscard]] CellThermalTransportProfiles computeCellThermalTransportProfiles(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue = nullptr);

// Evaluates local Rayleigh-Benard thermal boundary-layer plume permeability scale d_plume^2 / stokesDrag.
[[nodiscard]] double computeFacePermeabilityScaleSquareMeters(double maximumPlumeDiameterMeters,
                                                              double radialSpanMeters, double referenceDensity,
                                                              double localGravity, double thermalExpansionPerKelvin,
                                                              double thermalDiffusivitySquareMetersPerSecond,
                                                              double faceViscosityPascalSeconds,
                                                              double stokesDragCoefficient) noexcept;

} // namespace derivean::simulation::mantleConvection

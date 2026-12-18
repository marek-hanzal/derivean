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

struct SilicateMantleDepthProfile {
    std::uint32_t mantleBaseLayerIndex = 0U;
    double coreMantleBoundaryRadiusMeters = 0.0;
    double silicateMantleThicknessMeters = 1.0;
    double mantleTemperatureContrastKelvin = defaultBoundaryLayerReferenceTemperatureContrastKelvin;
    double globalMantleRayleighNumber = 0.0;
    double coreRayleighNumber = 0.0;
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

// Detects the true silicate mantle base (excluding metallic core layers) and computes the global EOS-consistent
// interior mantle Rayleigh number using silicate thickness D_mantle = R_surface - R_CMB.
[[nodiscard]] SilicateMantleDepthProfile computeSilicateMantleDepthProfile(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, const ConvectionNetwork& network,
    const CellThermalTransportProfiles& thermalProfiles, double meanSurfaceRadiusMeters) noexcept;

// Evaluates global Rayleigh-Benard boundary-layer permeability scale K_global = min(d_max^2 / stokesDrag,
// c_u * D_mantle^2 * Ra_mantle^(-1/3)) from the convecting interior mantle Rayleigh number (Turcotte & Schubert 2014
// Ch. 6 Eqs. 6.271, 6.362, 6.369; effective model prefactor c_u = 0.15 for spherical-shell Darcy projection) so local
// face mobility scales strictly as eta_face^(-1).
[[nodiscard]] double computeGlobalMantlePermeabilityScaleSquareMeters(double maximumPlumeDiameterMeters,
                                                                      double silicateMantleThicknessMeters,
                                                                      double globalMantleRayleighNumber,
                                                                      double stokesDragCoefficient) noexcept;

} // namespace derivean::simulation::mantleConvection

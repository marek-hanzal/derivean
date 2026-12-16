#pragma once
#include "thermodynamics/schema/RadiogenicIsotope.hpp"
#include "thermodynamics/schema/SimonGlatzelCurve.hpp"
#include <array>
#include <cstdint>
#include <optional>

namespace derivean::simulation::thermodynamics {
// Murnaghan (1944) compression with Simon-Glatzel (1929) melting band, thermal transport,
// radiative surface parameters, component-bound long-lived radiogenic isotopes, mechanical
// phase-mobility rheology parameters, Byerlee (1978) brittle failure parameters, optical
// matte diffuse RGB reflectance albedo, and data-driven petrologic differentiation /
// metamorphic / volcanic volatile exsolution laws.
// See docs/credits.md#universal-multi-material-equation-of-state, #planetary-thermal-evolution-v6,
// #radial-differentiation-and-isostasy-v6, #mantle-convection-and-crustal-tectonics-v6,
// and #six-species-dry-planetary-geology-and-plate-tectonics-v6.
struct MaterialEquationOfState {
    std::uint32_t component = 0U;
    SimonGlatzelCurve solidus{};
    std::optional<SimonGlatzelCurve> liquidus{};
    double meltingBandKelvin = 50.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    double latentHeatOfFusionJoulesPerKilogram = 0.0;
    double referenceDensityKilogramsPerCubicMeter = 0.0;
    double referenceBulkModulusPascals = 0.0;
    double bulkModulusPressureDerivative = 0.0;
    double thermalExpansionCoefficientPerKelvin = 0.0;
    double meltingExpansionFraction = 0.0;
    double referenceTemperatureKelvin = 300.0;
    double maximumPressurePascals = 1.0e12;
    double maximumTemperatureKelvin = 20000.0;
    double thermalConductivityWattsPerMeterKelvin = 0.0;
    double surfaceThermalEmissivity = 1.0;
    double surfaceBondAlbedo = 0.0;
    double radiogenicReferenceAgeSeconds = 0.0;
    std::array<RadiogenicIsotope, 4> radiogenicIsotopes{};
    double liquidViscosityPascalSeconds = 0.0;
    double solidReferenceViscosityPascalSeconds = 0.0;
    double solidActivationEnergyJoulesPerMole = 0.0;
    double activationVolumeCubicMetersPerMole = 0.0;
    double solidReferenceTemperatureKelvin = 0.0;
    double solidReferencePressurePascals = 0.0;
    // Smooth pressure-driven solid-state creep stiffening across a high-pressure mineral phase transition
    // (e.g. ringwoodite -> bridgmanite + ferropericlase near ~23.5 GPa / 660 km depth; Hager 1984; Bunge et al. 1996).
    double highPressureCreepTransitionPressurePascals = 0.0;
    double highPressureCreepTransitionWidthPascals = 0.0;
    double highPressureCreepViscosityMultiplier = 1.0;
    double meltPercolationThreshold = 0.0;
    double porousMeltExtractionThreshold = 0.02;
    double characteristicDropletDiameterMeters = 0.0;
    double internalFrictionCoefficient = 0.0;
    double cohesionPascals = 0.0;

    // Linear-RGB matte diffuse optical albedo in [0, 1] (USGS Spectral Library v7; Kokaly et al. 2017).
    double matteAlbedoRed = 0.14;
    double matteAlbedoGreen = 0.125;
    double matteAlbedoBlue = 0.105;

    // Conserved chemical family identifier (0 = individually conserved species).
    std::uint32_t conservedChemicalFamily = 0U;

    // Data-driven igneous partial-melt differentiation reaction (0 = no product).
    std::uint32_t partialMeltProductComponent = 0U;
    double partialMeltDifferentiationFraction = 0.0;
    double minimumDifferentiationPressurePascals = 0.0;
    double maximumDifferentiationPressurePascals = 1.0e12;

    // Data-driven solid-state high-pressure / retrograde metamorphic reaction (0 = no product).
    std::uint32_t metamorphicProductComponent = 0U;
    double metamorphicTransitionPressurePascals = 0.0;
    double metamorphicTransitionTemperatureKelvin = 1000.0;
    double metamorphicClapeyronSlopePascalsPerKelvin = 0.0;
    double metamorphicMinimumReactionTemperatureKelvin = 650.0;
    double metamorphicTimescaleSeconds = 0.0;
    bool metamorphicConvertsAbovePressure = true;

    // Data-driven volcanic volatile exsolution and surface condensation (0 = refractory non-volatile).
    double volatileCondensationTemperatureKelvin = 0.0;
    double volcanicExsolutionPartitionFactor = 0.0;
};
} // namespace derivean::simulation::thermodynamics

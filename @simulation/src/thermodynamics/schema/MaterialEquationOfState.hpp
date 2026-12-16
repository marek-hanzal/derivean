#pragma once
#include "thermodynamics/schema/RadiogenicIsotope.hpp"
#include "thermodynamics/schema/SimonGlatzelCurve.hpp"
#include <array>
#include <cstdint>
#include <optional>

namespace derivean::simulation::thermodynamics {
// Murnaghan (1944) compression with Simon-Glatzel (1929) melting band, thermal transport,
// radiative surface parameters, component-bound long-lived radiogenic isotopes, mechanical
// phase-mobility rheology parameters, and Byerlee (1978) brittle failure parameters.
// See docs/credits.md#universal-multi-material-equation-of-state, #planetary-thermal-evolution-v6,
// #radial-differentiation-and-isostasy-v6, and #mantle-convection-and-crustal-tectonics-v6.
struct MaterialEquationOfState {
    std::uint32_t component = 0;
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
    double meltPercolationThreshold = 0.0;
    double porousMeltExtractionThreshold = 0.02;
    double characteristicDropletDiameterMeters = 0.0;
    double internalFrictionCoefficient = 0.0;
    double cohesionPascals = 0.0;
};
} // namespace derivean::simulation::thermodynamics

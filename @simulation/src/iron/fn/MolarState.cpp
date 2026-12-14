#include "iron/fn/MolarState.hpp"
#include "iron/constant/Parameters.hpp"
#include "iron/fn/Magnetism.hpp"
#include "iron/schema/Compression.hpp"
#include <cmath>
#include <numeric>

namespace derivean::simulation::iron {
namespace {
constexpr double oscillatorScale = 3. * gasConstantJoulesPerMoleKelvin;

double oscillatorCapacity(double ratio, double occupation) {
    return oscillatorScale * ratio * ratio * occupation * (1. + occupation);
}

// Equations 2–17 at fixed volume. The reference subtractions also enter pressure and stiffness.
Compression compression(const Branch& branch, double volume, double temperature) {
    const double volumeRatio = volume / branch.referenceVolumeCubicMetersPerMole;
    const double lengthRatio = std::cbrt(volumeRatio);
    const double strain = 1. - lengthRatio;
    const double exponent = 1.5 * (branch.bulkModulusPressureDerivative - 1.);
    const double argument = exponent * strain;
    const double exponential = std::exp(argument);
    const double stiffness = branch.referenceBulkModulusPascals * exponential / (lengthRatio * lengthRatio);
    const double coldPressure = 3. * stiffness * strain;
    const double coldModulus = stiffness * (1. + strain * (exponent * lengthRatio + 1.));
    const double coldEnergy = 9. * branch.referenceBulkModulusPascals * branch.referenceVolumeCubicMetersPerMole *
                              (argument * exponential - std::expm1(argument)) / (exponent * exponent);
    const double logarithm = std::log(volumeRatio);
    const double gruneisenChange = branch.gruneisenParameter * std::expm1(branch.gruneisenExponent * logarithm);
    const double gruneisen = branch.gruneisenParameter + gruneisenChange;
    const double characteristic =
        branch.einsteinTemperatureKelvin * std::exp(-gruneisenChange / branch.gruneisenExponent);
    const double reference = branch.referenceTemperatureKelvin;
    const double ratio = characteristic / temperature;
    const double referenceRatio = characteristic / reference;
    const double occupation = 1. / std::expm1(ratio);
    const double referenceOccupation = 1. / std::expm1(referenceRatio);
    const double thermalPressure =
        gruneisen * oscillatorScale * characteristic * (occupation - referenceOccupation) / volume;
    const double thermalModulus = thermalPressure * (1. + gruneisen - branch.gruneisenExponent) -
                                  gruneisen * gruneisen *
                                      (temperature * oscillatorCapacity(ratio, occupation) -
                                       reference * oscillatorCapacity(referenceRatio, referenceOccupation)) /
                                      volume;

    const double electronic =
        oscillatorScale * branch.electronicCoefficientPerKelvin * std::exp(branch.electronicExponent * logarithm);
    const double electronicEnergy = 0.5 * electronic * (temperature - reference) * (temperature + reference);
    const double electronicPressure = branch.electronicExponent * electronicEnergy / volume;
    return {coldPressure + thermalPressure + electronicPressure,
            coldModulus + thermalModulus + (1. - branch.electronicExponent) * electronicPressure,
            coldEnergy,
            ratio,
            referenceRatio,
            electronic,
            electronicEnergy};
}

MolarState potential(const Branch& branch, double pressure, double temperature, double volume,
                     const Compression& state) {
    const double logarithm = std::log(-std::expm1(-state.oscillatorRatio));
    const double referenceLogarithm = std::log(-std::expm1(-state.referenceOscillatorRatio));
    double freeEnergy =
        branch.referenceEnergyJoulesPerMole + state.coldEnergyJoulesPerMole +
        oscillatorScale * (temperature * logarithm - branch.referenceTemperatureKelvin * referenceLogarithm) -
        state.electronicEnergyChangeJoulesPerMole;
    double entropy = oscillatorScale * (state.oscillatorRatio / std::expm1(state.oscillatorRatio) - logarithm) +
                     state.electronicCoefficient * temperature;
    if (branch.phase == Phase::bodyCenteredCubic) {
        double magneticEntropy;
        double referenceEntropy;
        freeEnergy += magneticFreeEnergyJoulesPerMole(temperature, magneticEntropy) -
                      magneticFreeEnergyJoulesPerMole(branch.referenceTemperatureKelvin, referenceEntropy);
        entropy += magneticEntropy;
    }
    double gibbsEnergy = freeEnergy + pressure * volume;
    if (branch.phase == Phase::liquid) {
        constexpr double residualEntropy = 2.12 * gasConstantJoulesPerMoleKelvin;
        entropy += residualEntropy;
        gibbsEnergy -= residualEntropy * (temperature - branch.referenceTemperatureKelvin);
        // Two compression measurements from Geballe et al. (2026), see docs/iron.md.
        // Apply the pressure derivative of the same additional Gibbs term to the returned volume.
        constexpr double limitingVolumeChange = 42.33493474475948e-9;
        constexpr double pressureScale = 51.15606540324908e9;
        const double ratio = pressure / (pressure + pressureScale);
        gibbsEnergy -= limitingVolumeChange * pressure * ratio;
        volume -= limitingVolumeChange * ratio * (2. - ratio);
    }
    return {gibbsEnergy, volume, entropy};
}
} // namespace

std::optional<MolarState> molarState(const Branch& branch, double pressurePascals, double temperatureKelvin) {
    // All candidate roots lie in this positive-stiffness interval (docs/iron.md).
    double lowerVolume = 4.e-6;
    double upperVolume = 8.7e-6;
    const double reference = branch.referenceBulkModulusPascals;
    double volume = branch.referenceVolumeCubicMetersPerMole *
                    std::pow(1. + branch.bulkModulusPressureDerivative * pressurePascals / reference,
                             -1. / branch.bulkModulusPressureDerivative);
    for (int iteration = 0; iteration < 56; ++iteration) {
        const auto state = compression(branch, volume, temperatureKelvin);
        if (!(state.bulkModulusPascals > 0.)) {
            return {};
        }
        const double residual = state.pressurePascals - pressurePascals;
        if (std::abs(residual) <= 0.002) {
            return potential(branch, pressurePascals, temperatureKelvin, volume, state);
        }
        if (residual > 0.) {
            lowerVolume = volume;
        } else {
            upperVolume = volume;
        }
        const double candidate = volume * (1. + residual / state.bulkModulusPascals);
        volume =
            candidate > lowerVolume && candidate < upperVolume ? candidate : std::midpoint(lowerVolume, upperVolume);
    }
    return {};
}
} // namespace derivean::simulation::iron

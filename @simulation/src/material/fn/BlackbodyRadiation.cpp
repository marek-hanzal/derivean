#include "material/fn/BlackbodyRadiation.hpp"

#include "material/constant/ThermodynamicConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::material {

namespace {

// Piecewise Gaussian CIE 1931 2-degree color matching approximations (Wyman, Sloan & Shirley 2013).
double evaluateCieXMatchingFunction(double wavelengthNanometers) noexcept {
    const double firstTerm = (wavelengthNanometers - 442.0) * (wavelengthNanometers < 442.0 ? 0.0624 : 0.0374);
    const double secondTerm = (wavelengthNanometers - 599.8) * (wavelengthNanometers < 599.8 ? 0.0264 : 0.0323);
    const double thirdTerm = (wavelengthNanometers - 501.1) * (wavelengthNanometers < 501.1 ? 0.0490 : 0.0382);
    return 0.362 * std::exp(-0.5 * firstTerm * firstTerm) +
           1.056 * std::exp(-0.5 * secondTerm * secondTerm) -
           0.065 * std::exp(-0.5 * thirdTerm * thirdTerm);
}

double evaluateCieYMatchingFunction(double wavelengthNanometers) noexcept {
    const double firstTerm = (wavelengthNanometers - 568.8) * (wavelengthNanometers < 568.8 ? 0.0213 : 0.0247);
    const double secondTerm = (wavelengthNanometers - 530.9) * (wavelengthNanometers < 530.9 ? 0.0613 : 0.0322);
    return 0.821 * std::exp(-0.5 * firstTerm * firstTerm) +
           0.286 * std::exp(-0.5 * secondTerm * secondTerm);
}

double evaluateCieZMatchingFunction(double wavelengthNanometers) noexcept {
    const double firstTerm = (wavelengthNanometers - 437.0) * (wavelengthNanometers < 437.0 ? 0.0845 : 0.0278);
    const double secondTerm = (wavelengthNanometers - 459.0) * (wavelengthNanometers < 459.0 ? 0.0385 : 0.0725);
    return 1.217 * std::exp(-0.5 * firstTerm * firstTerm) +
           0.681 * std::exp(-0.5 * secondTerm * secondTerm);
}

// Planck's spectral radiance B_lambda(lambda, T) in W/(sr*m^3) (Planck 1901).
double evaluatePlanckSpectralRadiance(double wavelengthMeters, double temperatureKelvin) noexcept {
    constexpr double firstRadiationConstant = 1.1910429723971884e-16; // 2 * h * c^2
    constexpr double secondRadiationConstant = 0.014387768775039337;  // h * c / k_B
    const double exponent = secondRadiationConstant / (wavelengthMeters * temperatureKelvin);
    if (exponent > 700.0) {
        return 0.0;
    }
    const double wavelengthFifthPower =
        wavelengthMeters * wavelengthMeters * wavelengthMeters * wavelengthMeters * wavelengthMeters;
    return firstRadiationConstant / (wavelengthFifthPower * std::expm1(exponent));
}

} // namespace

LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept {
    if (temperatureKelvin < 500.0) {
        return LinearRgbColor{0.0, 0.0, 0.0};
    }
    constexpr int wavelengthSampleCount = 41;
    constexpr double minimumWavelengthNanometers = 380.0;
    constexpr double wavelengthStepNanometers = 10.0;
    constexpr double wavelengthStepMeters = wavelengthStepNanometers * 1.0e-9;

    double tristimulusX = 0.0;
    double tristimulusY = 0.0;
    double tristimulusZ = 0.0;

    for (int sampleIndex = 0; sampleIndex < wavelengthSampleCount; ++sampleIndex) {
        const double wavelengthNanometers =
            minimumWavelengthNanometers + static_cast<double>(sampleIndex) * wavelengthStepNanometers;
        const double wavelengthMeters = wavelengthNanometers * 1.0e-9;
        const double spectralRadiance = evaluatePlanckSpectralRadiance(wavelengthMeters, temperatureKelvin);
        tristimulusX += spectralRadiance * evaluateCieXMatchingFunction(wavelengthNanometers) * wavelengthStepMeters;
        tristimulusY += spectralRadiance * evaluateCieYMatchingFunction(wavelengthNanometers) * wavelengthStepMeters;
        tristimulusZ += spectralRadiance * evaluateCieZMatchingFunction(wavelengthNanometers) * wavelengthStepMeters;
    }

    // Standard IEC 61966-2-1 CIE XYZ (D65) to linear sRGB matrix.
    const double redChannel = 3.2406 * tristimulusX - 1.5372 * tristimulusY - 0.4986 * tristimulusZ;
    const double greenChannel = -0.9689 * tristimulusX + 1.8758 * tristimulusY + 0.0415 * tristimulusZ;
    const double blueChannel = 0.0557 * tristimulusX - 0.2040 * tristimulusY + 1.0570 * tristimulusZ;

    return LinearRgbColor{
        std::max(0.0, redChannel),
        std::max(0.0, greenChannel),
        std::max(0.0, blueChannel),
    };
}

double computeRadiativeHeatFluxWattsPerSquareMeter(
    double thermalEmissivity,
    double temperatureKelvin,
    double spaceTemperatureKelvin
) noexcept {
    if (thermalEmissivity <= 0.0) {
        return 0.0;
    }
    const double surfaceTemperatureKelvin = std::max(temperatureKelvin, 0.0);
    const double backgroundTemperatureKelvin = std::max(spaceTemperatureKelvin, 0.0);
    const double temperatureDifferenceKelvin = surfaceTemperatureKelvin - backgroundTemperatureKelvin;
    if (temperatureDifferenceKelvin == 0.0) {
        return 0.0;
    }

    // Factor the difference of fourth powers as in the GPU diagnostic to retain precision near equilibrium.
    const double temperatureSumKelvin = surfaceTemperatureKelvin + backgroundTemperatureKelvin;
    const double sumOfSquaredTemperatures =
        surfaceTemperatureKelvin * surfaceTemperatureKelvin + backgroundTemperatureKelvin * backgroundTemperatureKelvin;
    return thermalEmissivity *
           stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
           ((temperatureDifferenceKelvin * temperatureSumKelvin) * sumOfSquaredTemperatures);
}

double computeSurfaceSolarAlbedo(const MaterialProperties& materialProperties) noexcept {
    const std::uint32_t hex = materialProperties.drySurfaceColorHex;
    const double linearRed = std::pow(static_cast<double>((hex >> 16U) & 0xFFU) / 255.0, 2.2);
    const double linearGreen = std::pow(static_cast<double>((hex >> 8U) & 0xFFU) / 255.0, 2.2);
    const double linearBlue = std::pow(static_cast<double>(hex & 0xFFU) / 255.0, 2.2);
    return std::clamp(0.2126 * linearRed + 0.7152 * linearGreen + 0.0722 * linearBlue, 0.0, 0.95);
}

} // namespace derivean::simulation::material

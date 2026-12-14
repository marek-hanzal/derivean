#include "forsterite/fn/Isobars.hpp"
#include "forsterite/constant/PostPerovskite.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::forsterite {
namespace {

// Integrated pressure powers. See docs/forsterite.md, "Compression and expansion".
double compression(double pressurePascals, double scalePascals, double exponent) {
    return std::pow(1. + pressurePascals / scalePascals, -exponent);
}

double integral(double pressurePascals, double scalePascals, double exponent) {
    const double power = 1. - exponent;
    return scalePascals * std::expm1(power * std::log1p(pressurePascals / scalePascals)) / power;
}

Isobar olivine(double pressurePascals) {
    return {47.765e-6 * integral(pressurePascals, 13.403e9, .19011),
            -2.56557e-9 * integral(pressurePascals, 12.7382e9, 1.07408),
            47.765e-6 * compression(pressurePascals, 13.403e9, .19011),
            2.56557e-9 * compression(pressurePascals, 12.7382e9, 1.07408)};
}

Isobar bridgmaniteAndPericlase(double pressurePascals) {
    // The volume fit uses a 3000 K isotherm. Transfer its integral to the common reference.
    const double expansion = 2.23490e-9 * compression(pressurePascals, 32.789e9, 1.20795);
    const double integralExpansion = 2.23490e-9 * integral(pressurePascals, 32.789e9, 1.20795);
    constexpr double differenceKelvin = referenceTemperatureKelvin - 3000.;
    return {148166.789752195 + 39.5512e-6 * integral(pressurePascals, 42.39394e9, .27568) +
                differenceKelvin * integralExpansion,
            -7.41535105913496 - integralExpansion,
            39.5512e-6 * compression(pressurePascals, 42.39394e9, .27568) + differenceKelvin * expansion, expansion};
}

Isobar compressedMineral(Isobar parent, double pressurePascals, double transitionPressureAtReferencePascals,
                         double slopePascalsPerKelvin, double volumeChangeCubicMetersPerMole) {
    parent.gibbsJoulesPerMole +=
        volumeChangeCubicMetersPerMole * (pressurePascals - transitionPressureAtReferencePascals);
    parent.entropyJoulesPerMoleKelvin += volumeChangeCubicMetersPerMole * slopePascalsPerKelvin;
    parent.volumeCubicMetersPerMole += volumeChangeCubicMetersPerMole;
    return parent;
}

} // namespace

SolidEnvelope solidEnvelope(double pressurePascals) {
    const auto forsterite = olivine(pressurePascals);
    const auto wadsleyite = compressedMineral(forsterite, pressurePascals,
                                              14.2e9 + 4.e6 * (referenceTemperatureKelvin - 1600.), 4.e6, -2.09e-6);
    const auto ringwoodite = compressedMineral(
        wadsleyite, pressurePascals, 10.32e9 + 6.91e6 * (referenceTemperatureKelvin - 273.15), 6.91e6, -.86e-6);
    const auto bridgmanite = bridgmaniteAndPericlase(pressurePascals);
    const auto postPerovskite = compressedMineral(bridgmanite, pressurePascals, transitionReferencePascals,
                                                  transitionSlopePascalsPerKelvin, -.27e-6);
    std::array candidates{&forsterite, &wadsleyite, &ringwoodite, &bridgmanite, &postPerovskite};
    std::ranges::sort(candidates, {}, &Isobar::entropyJoulesPerMoleKelvin);
    SolidEnvelope envelope;
    for (const auto* candidate : candidates) {
        double start = 0.;
        while (envelope.count > 0) {
            const auto* last = candidates[envelope.count - 1];
            const double difference = candidate->entropyJoulesPerMoleKelvin - last->entropyJoulesPerMoleKelvin;
            if (difference == 0.) {
                if (candidate->gibbsJoulesPerMole > last->gibbsJoulesPerMole) {
                    start = std::numeric_limits<double>::infinity();
                    break;
                }
            } else {
                // Use the original line where subtracting the large shared Gibbs terms would lose the crossing.
                start = candidate == &bridgmanite && last == &postPerovskite
                            ? transitionKelvin(pressurePascals)
                            : referenceTemperatureKelvin +
                                  (candidate->gibbsJoulesPerMole - last->gibbsJoulesPerMole) / difference;
                if (start >= envelope.startsKelvin[envelope.count - 1]) {
                    break;
                }
            }
            --envelope.count;
        }
        if (start <= maximumTemperatureKelvin) {
            envelope.startsKelvin[envelope.count] = envelope.count == 0 ? 0. : start;
            // The active prefix cannot reach a candidate we have yet to visit.
            candidates[envelope.count] = candidate;
            envelope.branches[envelope.count++] = *candidate;
        }
    }
    return envelope;
}

Isobar liquidIsobar(double pressurePascals) {
    // Integrate the fitted isotherm analytically, including at the zero-pressure reference.
    constexpr std::array coefficients{57.61646e-6,    -104.34884e-6, 521.95050e-6,
                                      -1073.68874e-6, 968.73595e-6,  -316.71472e-6};
    constexpr double scalePascals = 10.e9;
    const double logarithm = std::log1p(pressurePascals / scalePascals);
    const double ratio = 1. / (1. + pressurePascals / scalePascals);
    double volume = 0.;
    double pressureWork = 0.;
    for (std::size_t index = coefficients.size(); index > 0; --index) {
        const double power = 1.75 - static_cast<double>(index);
        const double coefficient = coefficients[index - 1];
        volume = volume * ratio + coefficient;
        pressureWork += coefficient * scalePascals * std::expm1(power * logarithm) / power;
    }
    return {pressureWork, 142000. / referenceTemperatureKelvin - 3.70e-9 * integral(pressurePascals, 15.2e9, .882),
            volume * std::sqrt(std::sqrt(ratio)), 3.70e-9 * compression(pressurePascals, 15.2e9, .882)};
}

double periclaseVolume(double pressurePascals, double temperatureKelvin) {
    return 12.82535e-6 * compression(pressurePascals, 26.1361e9, .26157) +
           (temperatureKelvin - 3000.) * .81893e-9 * compression(pressurePascals, 17.80846e9, 1.04212);
}

MolarState heated(const Isobar& branch, double temperatureKelvin, double heatCapacityJoulesPerMoleKelvin) {
    const double difference = temperatureKelvin - referenceTemperatureKelvin;
    const double heatingEntropy =
        heatCapacityJoulesPerMoleKelvin * std::log(temperatureKelvin / referenceTemperatureKelvin);
    return {branch.gibbsJoulesPerMole +
                (heatCapacityJoulesPerMoleKelvin - branch.entropyJoulesPerMoleKelvin) * difference -
                temperatureKelvin * heatingEntropy,
            branch.entropyJoulesPerMoleKelvin + heatingEntropy,
            branch.volumeCubicMetersPerMole + branch.expansionCubicMetersPerMoleKelvin * difference};
}
} // namespace derivean::simulation::forsterite

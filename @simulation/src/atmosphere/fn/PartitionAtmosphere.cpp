#include "atmosphere/fn/PartitionAtmosphere.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::atmosphere {
namespace {

// CIAAW 2024 abridged weights, converted to kilograms per mole.
constexpr double hydrogenMass = 0.001008;
constexpr double carbonMass = 0.012011;
constexpr double nitrogenMass = 0.014007;
constexpr double oxygenMass = 0.015999;
constexpr double waterMass = 2.0 * hydrogenMass + oxygenMass;
constexpr double carbonDioxideMass = carbonMass + 2.0 * oxygenMass;
constexpr double pascalsPerBar = 100000.0;
constexpr double gasConstantJoulesPerMoleKelvin = 8.31446261815324;

// Bower et al. (2022), figure 4. Inherited partition at the last
// interface equilibration, independent of today's potential temperature.
constexpr double temperatureKelvin = 2700.0;
constexpr double offsetFromIronWustiteLog10 = 0.5;
constexpr double thermalEnergyPerMole = gasConstantJoulesPerMoleKelvin * temperatureKelvin;

double oxygenPressureBars() noexcept {
    // Bower equations 7–8, ideal gases relative to a standard state of one bar.
    const double energy = -244118.0 + temperatureKelvin * (115.559 - 8.474 * std::log(temperatureKelvin));
    return std::exp(2.0 * energy / thermalEnergyPerMole + std::numbers::ln10 * offsetFromIronWustiteLog10);
}

double waterPressureBars(double hydrogenKilograms, double meltKilograms, double molesPerBar,
                         double waterToHydrogen) noexcept {
    // Sossi et al. (2023), 524 ppm by mass per square root of bar.
    // In sqrt(pWater), gas is quadratic and dissolved hydrogen linear.
    const double gas = 2.0 * hydrogenMass * molesPerBar * (1.0 + 1.0 / waterToHydrogen);
    const double dissolved = meltKilograms * 524.0e-6 * (2.0 * hydrogenMass / waterMass);
    const double root =
        2.0 * hydrogenKilograms / (dissolved + std::sqrt(dissolved * dissolved + 4.0 * gas * hydrogenKilograms));
    return root * root;
}

std::optional<double> carbonDioxidePressureBars(double carbonKilograms, double meltKilograms, double molesPerBar,
                                                double dioxideToMonoxide) noexcept {
    if (carbonKilograms == 0.0) {
        return 0.0;
    }
    const double gas = carbonMass * molesPerBar * (1.0 + 1.0 / dioxideToMonoxide);
    const auto inventory = [=](double pressureBars) {
        // Bower equations 2–3, basalt proxy. Convert ppm by mass to a fraction.
        const double moleFraction =
            3.8e-7 * pressureBars * std::exp(-2.3 * (pressureBars - 1.0) / thermalEnergyPerMole);
        const double massFraction = 44.0 * moleFraction / (36.594 - 44.0 * moleFraction);
        return gas * pressureBars + meltKilograms * massFraction * carbonMass / carbonDioxideMass;
    };
    double lower = 0.0;
    double upper = std::min(815.0, carbonKilograms / gas);
    // The dissolved and gaseous inventories both increase up to the fit limit.
    if (inventory(upper) < carbonKilograms) {
        return std::nullopt;
    }
    for (int iteration = 0; iteration < 56; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        if (inventory(middle) < carbonKilograms) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return std::midpoint(lower, upper);
}

double nitrogenPressureBars(double nitrogenKilograms, double meltKilograms, double molesPerBar) noexcept {
    // Libourel et al. (2003), molecular branch, mol per gram per atmosphere.
    constexpr double dissolvedMolesPerKilogramBar = 2.21e-9 * 1000.0 / 1.01325;
    return nitrogenKilograms / (2.0 * nitrogenMass * (molesPerBar + meltKilograms * dissolvedMolesPerKilogramBar));
}

chemistry::ElementMasses gasElements(const std::array<double, gasCount>& pressureBars, double molesPerBar) noexcept {
    chemistry::ElementMasses elements{};
    elements[chemistry::hydrogen] =
        2.0 * hydrogenMass * molesPerBar * (pressureBars[molecularHydrogen] + pressureBars[water]);
    elements[chemistry::carbon] =
        carbonMass * molesPerBar * (pressureBars[carbonMonoxide] + pressureBars[carbonDioxide]);
    elements[chemistry::nitrogen] = 2.0 * nitrogenMass * molesPerBar * pressureBars[molecularNitrogen];
    elements[chemistry::oxygen] = oxygenMass * molesPerBar *
                                  (pressureBars[water] + pressureBars[carbonMonoxide] +
                                   2.0 * (pressureBars[carbonDioxide] + pressureBars[molecularOxygen]));
    return elements;
}

} // namespace

std::optional<InitialAtmosphere> partitionAtmosphere(const chemistry::ElementMasses& primitiveMantle,
                                                     double planetMassKilograms, double radiusMeters) noexcept {
    const double total = std::accumulate(primitiveMantle.begin(), primitiveMantle.end(), 0.0);
    if (!std::isfinite(planetMassKilograms) || !(planetMassKilograms > total && total > 0.0) || !(radiusMeters > 0.0) ||
        std::ranges::any_of(primitiveMantle, [](double mass) {
            return !(mass >= 0.0);
        })) {
        return std::nullopt;
    }
    const double radiusSquared = radiusMeters * radiusMeters;
    const double acceleration = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                planetMassKilograms / radiusSquared;
    const double kilogramsPerBar = 4.0 * std::numbers::pi * radiusSquared * pascalsPerBar / acceleration;
    if (!std::isfinite(kilogramsPerBar) || !(kilogramsPerBar > 0.0)) {
        return std::nullopt;
    }
    // Bower equations 4–5. Both couples exchange oxygen with the same buffered melt.
    const double oxygen = oxygenPressureBars();
    const double waterRatio = std::sqrt(oxygen) * std::pow(10.0, 13152.0 / temperatureKelvin - 3.039);
    const double carbonRatio = std::sqrt(oxygen) * std::pow(10.0, 14468.0 / temperatureKelvin - 4.348);

    // Every gas shares the column's mean molar mass (Bower C9).
    // Only publish a joint solution of the wet melt mass and gas mass.
    double melt = total;
    double mean = carbonMass + oxygenMass;
    for (int iteration = 0; iteration < 64; ++iteration) {
        const double molesPerBar = kilogramsPerBar / mean;
        std::array<double, gasCount> pressure{};
        pressure[molecularOxygen] = oxygen;
        pressure[water] = waterPressureBars(primitiveMantle[chemistry::hydrogen], melt, molesPerBar, waterRatio);
        pressure[molecularHydrogen] = pressure[water] / waterRatio;
        const auto dioxide =
            carbonDioxidePressureBars(primitiveMantle[chemistry::carbon], melt, molesPerBar, carbonRatio);
        if (!dioxide) {
            return std::nullopt;
        }
        pressure[carbonDioxide] = *dioxide;
        pressure[carbonMonoxide] = *dioxide / carbonRatio;
        pressure[molecularNitrogen] = nitrogenPressureBars(primitiveMantle[chemistry::nitrogen], melt, molesPerBar);
        const double sum = std::accumulate(pressure.begin(), pressure.end(), 0.0);
        const double nextMelt = total - kilogramsPerBar * sum;
        if (!(nextMelt > 0.0) || !(sum > 0.0) || !(pressure[water] < 2000.0)) {
            return std::nullopt;
        }
        const auto elements = gasElements(pressure, molesPerBar);
        const double mass = std::accumulate(elements.begin(), elements.end(), 0.0);
        const double nextMean = mass / (molesPerBar * sum);
        constexpr double relativeTolerance = 1.0e-14;
        if (std::abs(nextMean / mean - 1.0) <= relativeTolerance &&
            std::abs(nextMelt / melt - 1.0) <= relativeTolerance) {
            for (std::size_t index = 0; index < elements.size(); ++index) {
                if (!(elements[index] >= 0.0 && elements[index] <= primitiveMantle[index])) {
                    return std::nullopt;
                }
            }
            // Dissolved concentrations are water and carbon dioxide equivalents
            // relative to dry oxides. The same oxygen cannot also enter the gas.
            const double dissolvedOxygen =
                (primitiveMantle[chemistry::hydrogen] - elements[chemistry::hydrogen]) * oxygenMass /
                    (2.0 * hydrogenMass) +
                (primitiveMantle[chemistry::carbon] - elements[chemistry::carbon]) * 2.0 * oxygenMass / carbonMass;
            if (!(dissolvedOxygen <= primitiveMantle[chemistry::oxygen] - elements[chemistry::oxygen])) {
                return std::nullopt;
            }
            for (double& value : pressure) {
                value *= pascalsPerBar;
            }
            return InitialAtmosphere{.elements = elements,
                                     .partialPressuresPascals = pressure,
                                     .surfacePressurePascals = sum * pascalsPerBar,
                                     .meanMolarMassKilogramsPerMole = mean,
                                     .equilibrationTemperatureKelvin = temperatureKelvin,
                                     .oxygenFugacityOffsetLog10 = offsetFromIronWustiteLog10};
        }
        melt = nextMelt;
        mean = nextMean;
    }
    return std::nullopt;
}

} // namespace derivean::simulation::atmosphere

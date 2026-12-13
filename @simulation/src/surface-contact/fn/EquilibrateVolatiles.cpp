#include "surface-contact/fn/EquilibrateVolatiles.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "atmosphere/fn/Solubility.hpp"
#include "surface-contact/fn/SilicateVapor.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::atmosphere {
namespace {

// Express the fugacities in terms of CO, sqrt(H2), sqrt(N2) and sqrt(O2).
// The standard pressure is one bar. No external oxygen buffer after impact.
GasAmounts equilibriumConstants(const GasAmounts& gibbs) noexcept {
    GasAmounts constants{};
    const double oxygen = .5 * gibbs[molecularOxygen];
    const double nitrogen = .5 * gibbs[molecularNitrogen];
    const double hydrogen = .5 * gibbs[molecularHydrogen];
    constants[water] = std::exp(gibbs[molecularHydrogen] + oxygen - gibbs[water]);
    constants[carbonDioxide] = std::exp(gibbs[carbonMonoxide] + oxygen - gibbs[carbonDioxide]);
    constants[atomicOxygen] = std::exp(oxygen - gibbs[atomicOxygen]);
    constants[atomicHydrogen] = std::exp(hydrogen - gibbs[atomicHydrogen]);
    constants[hydroxyl] = std::exp(hydrogen + oxygen - gibbs[hydroxyl]);
    constants[atomicNitrogen] = std::exp(nitrogen - gibbs[atomicNitrogen]);
    constants[nitrogenMonoxide] = std::exp(nitrogen + oxygen - gibbs[nitrogenMonoxide]);
    return constants;
}

double positiveRoot(double quadratic, double linear, double inventory) noexcept {
    return inventory == 0. ? 0. : 2. * inventory / (linear + std::sqrt(linear * linear + 4. * quadratic * inventory));
}

// H and N close analytically. The small carbonate pressure correction
// needs a scalar iteration. Only the oxygen surplus above CO remains.
double speciate(VolatilePartition& result, const chemistry::ElementMasses& mobile, const GasAmounts& constants,
                double temperature, double solvent, double molesPerBar, double rootOxygen) noexcept {
    auto& gas = result.gasMoles;
    auto& dissolved = result.dissolvedMoles;
    const double hydrogen = mobile[chemistry::hydrogen] / hydrogenMass;
    const double nitrogen = mobile[chemistry::nitrogen] / nitrogenMass;
    const double carbon = mobile[chemistry::carbon] / carbonMass;
    const double waterRatio = constants[water] * rootOxygen;
    const double hydroxylRatio = constants[hydroxyl] * rootOxygen;
    const double dissolvedWater = solvent * waterFractionPerRootBar * std::sqrt(waterRatio) / waterMass;
    const double rootHydrogen =
        positiveRoot(2. * molesPerBar * (1. + waterRatio),
                     molesPerBar * (constants[atomicHydrogen] + hydroxylRatio) + 2. * dissolvedWater, hydrogen);
    gas[molecularHydrogen] = molesPerBar * rootHydrogen * rootHydrogen;
    gas[water] = gas[molecularHydrogen] * waterRatio;
    gas[atomicHydrogen] = molesPerBar * rootHydrogen * constants[atomicHydrogen];
    gas[hydroxyl] = molesPerBar * rootHydrogen * hydroxylRatio;
    dissolved[water] = dissolvedWater * rootHydrogen;

    const double monoxideRatio = constants[nitrogenMonoxide] * rootOxygen;
    const double rootNitrogen = positiveRoot(2. * (molesPerBar + solvent * nitrogenMolesPerKilogramBar),
                                             molesPerBar * (constants[atomicNitrogen] + monoxideRatio), nitrogen);
    gas[molecularNitrogen] = molesPerBar * rootNitrogen * rootNitrogen;
    gas[atomicNitrogen] = molesPerBar * rootNitrogen * constants[atomicNitrogen];
    gas[nitrogenMonoxide] = molesPerBar * rootNitrogen * monoxideRatio;
    dissolved[molecularNitrogen] = solvent * nitrogenMolesPerKilogramBar * rootNitrogen * rootNitrogen;

    const double carbonRatio = constants[carbonDioxide] * rootOxygen;
    double pressure = carbon * carbonRatio / (molesPerBar * (1. + carbonRatio));
    for (unsigned iteration = 0; iteration < 16; ++iteration) {
        const double uptake = solvent * carbonateFractionPerBar(pressure, temperature) / carbonDioxideMass;
        gas[carbonMonoxide] = carbon / (1. + carbonRatio * (1. + uptake / molesPerBar));
        gas[carbonDioxide] = gas[carbonMonoxide] * carbonRatio;
        result.carbonDioxideBars = gas[carbonDioxide] / molesPerBar;
        dissolved[carbonDioxide] = result.carbonDioxideBars * uptake;
        if (std::abs(result.carbonDioxideBars - pressure) <= 1.e-13 * pressure) {
            break;
        }
        pressure = result.carbonDioxideBars;
        if (iteration == 15) {
            return NAN;
        }
    }
    gas[molecularOxygen] = molesPerBar * rootOxygen * rootOxygen;
    gas[atomicOxygen] = molesPerBar * constants[atomicOxygen] * rootOxygen;
    return gas[carbonDioxide] + dissolved[carbonDioxide] + gas[water] + dissolved[water] + gas[hydroxyl] +
           gas[nitrogenMonoxide] + 2. * gas[molecularOxygen] + gas[atomicOxygen];
}

bool closeOxygen(VolatilePartition& result, const chemistry::ElementMasses& mobile, const GasAmounts& constants,
                 double temperature, double solvent, double molesPerBar, double& rootOxygen) noexcept {
    const double available = mobile[chemistry::oxygen] / oxygenMass - mobile[chemistry::carbon] / carbonMass;
    if (!(available >= 0.)) {
        return false;
    }
    double lower = 0., upper = std::sqrt(.5 * available / molesPerBar);
    rootOxygen = std::min(rootOxygen, upper);
    const auto needed = [&](double value) {
        return speciate(result, mobile, constants, temperature, solvent, molesPerBar, value);
    };
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double used = needed(rootOxygen);
        const double residual = used - available;
        if (!std::isfinite(residual)) {
            return false;
        }
        if (std::abs(residual) <= 1.e-13 * available) {
            return true;
        }
        (residual < 0. ? lower : upper) = rootOxygen;
        // A relative finite difference only selects the next Newton trial.
        const double step = rootOxygen * 1.e-6;
        const double next = rootOxygen - residual * step / (needed(rootOxygen + step) - used);
        rootOxygen = next > lower && next < upper ? next : std::midpoint(lower, upper);
    }
    return false;
}
} // namespace

std::optional<VolatilePartition> equilibrateVolatiles(const chemistry::ElementMasses& mobile, double dryKilograms,
                                                      double gravity, double temperatureKelvin,
                                                      const GasAmounts& gibbsOverGasConstantTemperature) noexcept {
    if (!(dryKilograms >= 0. && gravity > 0. && temperatureKelvin >= 2000. && temperatureKelvin <= 5500.) ||
        std::ranges::any_of(mobile, [](double mass) {
            return !(mass >= 0. && std::isfinite(mass));
        })) {
        return {};
    }
    // This balance has no sink for any other element.
    for (std::size_t index = chemistry::fluorine; index < mobile.size(); ++index) {
        if (mobile[index] != 0.) {
            return {};
        }
    }
    const auto constants = equilibriumConstants(gibbsOverGasConstantTemperature);
    const double saturation = saturationBars(temperatureKelvin);
    const double available = std::accumulate(mobile.begin(), mobile.end(), 0.);
    double molesPerBar = chemistry::referencePressurePascals / (gravity * vaporKilogramsPerMole);
    double rootOxygen = 1.;
    double previousScale = 0., previousResidual = 0.;
    VolatilePartition result;
    for (unsigned iteration = 0; iteration < 32; ++iteration) {
        result.vaporKilograms = std::min(dryKilograms, saturation * molesPerBar * vaporKilogramsPerMole);
        const double solvent = dryKilograms - result.vaporKilograms;
        if (!closeOxygen(result, mobile, constants, temperatureKelvin, solvent, molesPerBar, rootOxygen)) {
            return {};
        }
        const auto dissolved = gasElements(result.dissolvedMoles, 1.);
        const double mass = available - std::accumulate(dissolved.begin(), dissolved.end(), 0.) + result.vaporKilograms;
        result.pressurePascals = gravity * mass;
        const double moles = std::accumulate(result.gasMoles.begin(), result.gasMoles.end(), 0.) +
                             result.vaporKilograms / vaporKilogramsPerMole;
        if (!(result.pressurePascals > 0. && std::isfinite(result.pressurePascals))) {
            return {};
        }
        const double updated = moles * chemistry::referencePressurePascals / result.pressurePascals;
        const double residual = updated - molesPerBar;
        if (std::abs(residual) <= 2.e-13 * molesPerBar) {
            if (!(result.carbonDioxideBars <= maximumCarbonDioxideBars &&
                  result.gasMoles[water] < maximumWaterBars * molesPerBar)) {
                return {};
            }
            return result;
        }
        double next = updated;
        if (iteration > 0 && residual != previousResidual) {
            const double trial = molesPerBar - residual * (molesPerBar - previousScale) / (residual - previousResidual);
            if (trial > 0. && std::isfinite(trial)) {
                next = trial;
            }
        }
        previousScale = molesPerBar;
        previousResidual = residual;
        molesPerBar = next;
    }
    return {};
}
} // namespace derivean::simulation::atmosphere

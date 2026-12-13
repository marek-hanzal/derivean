#include "surface-contact/fn/SurfaceContact.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "atmosphere/fn/Solubility.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "surface-contact/fn/EquilibrateVolatiles.hpp"
#include "surface-contact/fn/SurfaceEnthalpy.hpp"

namespace derivean::simulation::atmosphere {
namespace {

GasAmounts dissolvedEquivalents(const chemistry::ElementMasses& rock) noexcept {
    GasAmounts moles{};
    moles[water] = rock[chemistry::hydrogen] / (2. * hydrogenMass);
    moles[carbonDioxide] = rock[chemistry::carbon] / carbonMass;
    moles[molecularNitrogen] = rock[chemistry::nitrogen] / (2. * nitrogenMass);
    return moles;
}

// Replace the wet parcel's share of dry heat capacity by that of the
// dissolved equivalents. The T-independent uptake laws imply zero heat
// of solution in this approximation. Carbonate retains its pressure term.
double dissolvedCorrection(const GasAmounts& dissolved, double carbonateBars, const GasProperties& properties,
                           double specificEnthalpy) noexcept {
    return molecularEnthalpy(dissolved, properties) + dissolved[carbonDioxide] * carbonatePressureWork(carbonateBars) -
           totalKilograms(gasElements(dissolved, 1.)) * specificEnthalpy;
}

bool validMasses(const auto& amounts) noexcept {
    return std::ranges::all_of(amounts, [](double amount) {
        return amount >= 0. && std::isfinite(amount);
    });
}

} // namespace

std::optional<SurfacePair> surfaceContact(const SurfacePair& before, double gravity, double kelvinPerPascal,
                                          double startingTemperatureKelvin) noexcept {
    const auto& input = before.column;
    const auto initialGas = gasProperties(input.contactTemperatureKelvin);
    const double rockMass = totalKilograms(before.rockElements);
    const auto parcel = magma::evaluateReferenceSilicate(rockMass, before.rockEnthalpyJoules);
    if (!initialGas || !parcel || parcel->meltFraction < 1. || !(gravity > 0. && kelvinPerPascal >= 0.) ||
        !validMasses(before.rockElements) || !validMasses(input.gasMoles) || !validMasses(input.vaporElements)) {
        return {};
    }
    const auto dissolved = dissolvedEquivalents(before.rockElements);
    const auto bound = gasElements(dissolved, 1.);
    const auto free = gasElements(input.gasMoles, 1.);
    chemistry::ElementMasses mobile{}, dry{};
    for (std::size_t index = 0; index < dry.size(); ++index) {
        mobile[index] = free[index] + bound[index];
        dry[index] = before.rockElements[index] - bound[index] + input.vaporElements[index];
    }
    // Consume H/C/N exactly even when the molar round trip lost an ulp.
    for (auto element : {chemistry::hydrogen, chemistry::carbon, chemistry::nitrogen}) {
        if (input.vaporElements[element] != 0.) {
            return {};
        }
        dry[element] = 0.;
    }
    const double dryMass = totalKilograms(dry);
    const double vapor = totalKilograms(input.vaporElements);
    const double gasMass = totalKilograms(free) + vapor;
    const double gasMoles =
        std::accumulate(input.gasMoles.begin(), input.gasMoles.end(), 0.) + vapor / vaporKilogramsPerMole;
    const double initialPressure = gasMass * gravity;
    const double carbonBars = gasMoles > 0. ? initialPressure / chemistry::referencePressurePascals *
                                                  (input.gasMoles[carbonDioxide] / gasMoles)
                                            : 0.;
    const double initialTemperature = parcel->potentialTemperatureKelvin + kelvinPerPascal * initialPressure;
    const auto initialRock = gasProperties(initialTemperature);
    if (!initialRock || bound[chemistry::oxygen] > before.rockElements[chemistry::oxygen] || !validMasses(dry) ||
        !(dryMass > 0.)) {
        return {};
    }
    const double initialCorrection =
        dissolvedCorrection(dissolved, carbonBars, *initialRock, before.rockEnthalpyJoules / rockMass);
    const double inherited = columnEnthalpy(input.gasMoles, vapor, input.contactTemperatureKelvin, *initialGas);
    // Secant iteration with a bounded fallback. Every evaluation starts with
    // the same atoms and energy. No exchange is committed on a failed solve.
    double lower = 2000., upper = 5500.;
    double temperature = startingTemperatureKelvin >= lower && startingTemperatureKelvin <= upper
                             ? startingTemperatureKelvin
                             : initialTemperature;
    double previousTemperature = 0., previousResidual = 0.;
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const auto properties = gasProperties(temperature);
        if (!properties) {
            return {};
        }
        const auto split =
            equilibrateVolatiles(mobile, dryMass, gravity, temperature, properties->gibbsOverGasConstantTemperature);
        if (!split) {
            return {};
        }
        const auto uptake = gasElements(split->dissolvedMoles, 1.);
        const double remaining = dryMass - split->vaporKilograms + totalKilograms(uptake);
        const double potential = temperature - kelvinPerPascal * split->pressurePascals;
        const double specific = magma::referenceEnthalpyJoulesPerKilogram(potential);
        const double gasHeat = columnEnthalpy(split->gasMoles, split->vaporKilograms, temperature, *properties);
        const double correction =
            dissolvedCorrection(split->dissolvedMoles, split->carbonDioxideBars, *properties, specific);
        const double exchange = (gasHeat - inherited) + (correction - initialCorrection);
        const double residual = remaining * specific - before.rockEnthalpyJoules + exchange;
        if (!std::isfinite(residual)) {
            return {};
        }
        if (std::abs(residual) <= 2.e-13 * (std::abs(before.rockEnthalpyJoules) + std::abs(inherited))) {
            const auto interval = magma::meltingInterval(split->pressurePascals);
            if (!interval || temperature < interval->liquidusKelvin || potential < magma::referenceLiquidusKelvin ||
                !(remaining > 0.)) {
                return {};
            }
            SurfacePair after;
            auto& column = after.column;
            for (std::size_t index = 0; index < dry.size(); ++index) {
                column.vaporElements[index] = dry[index] * (split->vaporKilograms / dryMass);
                after.rockElements[index] = dry[index] - column.vaporElements[index] + uptake[index];
            }
            after.rockEnthalpyJoules = remaining * specific;
            column.gasMoles = split->gasMoles;
            column.momentumKilogramMetersPerSecond = input.momentumKilogramMetersPerSecond;
            column.contactTemperatureKelvin = temperature;
            column.surfacePressurePascals = split->pressurePascals;
            column.gasEnthalpyJoules = gasHeat;
            column.dissolvedCorrectionChangeJoules = correction - initialCorrection;
            column.energyFromRockJoules = exchange;
            column.massFromRockKilograms = rockMass - remaining;
            column.energyResidualJoules = residual;
            return after;
        }
        (residual < 0. ? lower : upper) = temperature;
        const double slope = iteration == 0 ? magma::liquidHeatCapacityJoulesPerKilogramKelvin * rockMass
                                            : (residual - previousResidual) / (temperature - previousTemperature);
        const double next = temperature - residual / slope;
        previousTemperature = temperature;
        previousResidual = residual;
        temperature = next > lower && next < upper ? next : std::midpoint(lower, upper);
    }
    return {};
}
} // namespace derivean::simulation::atmosphere

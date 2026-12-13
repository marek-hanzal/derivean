#include "atmosphere/fn/GasColumnMoles.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "surface-contact/fn/SurfaceEnthalpy.hpp"
#include <algorithm>
#include <limits>

namespace derivean::simulation::atmosphere {
namespace {
bool matches(double actual, double expected) noexcept {
    return std::isfinite(expected) && std::abs(actual - expected) <= 1.e-11 * std::abs(expected);
}

// Scale before summation in storage, after summation in the contact solve.
// Negative formation terms can cancel the vapor heat. Bound roundoff by
// the unsigned sum, allowing both evaluations of 25 vapor and 11 gas terms.
bool matchesColumnEnthalpy(const AtmosphereColumn& column, double vapor, const GasProperties& properties) noexcept {
    const auto temperature = column.contactTemperatureKelvin;
    const auto expected = columnEnthalpy(column.gasMoles, vapor, temperature, properties);
    double magnitude = columnEnthalpy({}, vapor, temperature, properties);
    for (std::size_t species = 0; species < gasCount; ++species) {
        magnitude += std::abs(column.gasMoles[species] * properties.enthalpyJoulesPerMole[species]);
    }
    constexpr double tolerance = 128. * std::numeric_limits<double>::epsilon();
    return std::isfinite(magnitude) && std::abs(column.gasEnthalpyJoules - expected) <= tolerance * magnitude;
}

std::optional<GasAmounts> reduce(InitialAtmosphere& summary, std::span<const AtmosphereColumn> columns,
                                 std::span<const double> areas, double gravity, bool validate) noexcept {
    if (columns.empty() || columns.size() != areas.size() || !(gravity > 0.)) {
        return {};
    }
    GasAmounts totals{};
    double area = 0., vaporMass = 0., inheritedMassPerArea = 0., inheritedHeatPerArea = 0.;
    for (std::size_t index = 0; index < columns.size(); ++index) {
        const auto& column = columns[index];
        const double vapor = totalKilograms(column.vaporElements);
        const double count =
            std::accumulate(column.gasMoles.begin(), column.gasMoles.end(), 0.) + vapor / vaporKilogramsPerMole;
        const double mass = totalKilograms(gasElements(column.gasMoles, 1.)) + vapor;
        if (!(areas[index] > 0. && count > 0.) ||
            !matches(column.surfacePressurePascals, gravity * mass / areas[index])) {
            return {};
        }
        if (validate) {
            const auto properties = gasProperties(column.contactTemperatureKelvin);
            const double initial = (mass - column.massFromRockKilograms) / areas[index];
            // Undo local exchange. Before contact every column received the
            // same gas per unit area with the same composition and temperature.
            const double initialHeat =
                (column.gasEnthalpyJoules + column.dissolvedCorrectionChangeJoules - column.energyFromRockJoules) /
                areas[index];
            if (index == 0) {
                inheritedMassPerArea = initial;
                inheritedHeatPerArea = initialHeat;
            }
            const double vaporBars = column.surfacePressurePascals / chemistry::referencePressurePascals *
                                     (vapor / vaporKilogramsPerMole) / count;
            if (!properties || !(initial > 0.) || !matches(initial, inheritedMassPerArea) ||
                !matches(initialHeat, inheritedHeatPerArea) ||
                !matches(vaporBars, saturationBars(column.contactTemperatureKelvin)) ||
                !std::isfinite(column.energyFromRockJoules) || !std::isfinite(column.massFromRockKilograms) ||
                !(std::abs(column.energyResidualJoules) <=
                  1.e-10 * (std::abs(column.energyFromRockJoules) + std::abs(column.gasEnthalpyJoules))) ||
                !matchesColumnEnthalpy(column, vapor, *properties)) {
                return {};
            }
        }
        area += areas[index];
        vaporMass += vapor;
        const double weightPerMole = column.surfacePressurePascals * areas[index] / count;
        summary.vaporPressurePascals += weightPerMole * vapor / vaporKilogramsPerMole;
        for (std::size_t species = 0; species < gasCount; ++species) {
            const double quantity = column.gasMoles[species];
            if (!(quantity >= 0.)) {
                return {};
            }
            totals[species] += quantity;
            summary.partialPressuresPascals[species] += weightPerMole * quantity;
        }
        for (std::size_t element = 0; element < chemistry::elementCount; ++element) {
            if (!(column.vaporElements[element] >= 0.) ||
                (element < chemistry::oxygen && column.vaporElements[element] != 0.)) {
                return {};
            }
            summary.elements[element] += column.vaporElements[element];
        }
    }
    const auto volatileMasses = gasElements(totals, 1.);
    for (std::size_t element = 0; element < chemistry::elementCount; ++element) {
        summary.elements[element] += volatileMasses[element];
    }
    const double mass = totalKilograms(summary.elements);
    summary.meanMolarMassKilogramsPerMole =
        mass / (std::accumulate(totals.begin(), totals.end(), 0.) + vaporMass / vaporKilogramsPerMole);
    summary.surfacePressurePascals = mass * gravity / area;
    summary.vaporPressurePascals /= area;
    for (double& pressure : summary.partialPressuresPascals) {
        pressure /= area;
    }
    return totals;
}
} // namespace

bool summarizeColumns(InitialAtmosphere& gas, std::span<const double> areas, double gravity) noexcept {
    InitialAtmosphere summary;
    if (!reduce(summary, gas.columns, areas, gravity, false)) {
        return false;
    }
    summary.equilibrationTemperatureKelvin = gas.equilibrationTemperatureKelvin;
    summary.oxygenFugacityOffsetLog10 = gas.oxygenFugacityOffsetLog10;
    summary.columns = std::move(gas.columns);
    gas = std::move(summary);
    return true;
}

std::optional<GasAmounts> gasColumnMoles(const InitialAtmosphere& gas, std::span<const double> areas,
                                         double gravity) noexcept {
    InitialAtmosphere summary;
    const auto totals = reduce(summary, gas.columns, areas, gravity, true);
    if (!totals || !matches(gas.surfacePressurePascals, summary.surfacePressurePascals) ||
        !matches(gas.meanMolarMassKilogramsPerMole, summary.meanMolarMassKilogramsPerMole) ||
        !matches(gas.vaporPressurePascals, summary.vaporPressurePascals) ||
        !std::ranges::equal(gas.partialPressuresPascals, summary.partialPressuresPascals, matches) ||
        !std::ranges::equal(gas.elements, summary.elements, matches)) {
        return {};
    }
    return totals;
}
} // namespace derivean::simulation::atmosphere

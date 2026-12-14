#include "initial-equilibrium-column/fn/Expand.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/ShellMechanics.hpp"
#include "initial-equilibrium-pressure/fn/Integrate.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>

namespace derivean::simulation::initialEquilibrium {
namespace {
using hydrostatic::RadialShell;

std::expected<thermodynamics::ThermodynamicState, std::string> material(const RadialShell& shell,
                                                                        double pressurePascals,
                                                                        double specificEntropyJoulesPerKilogramKelvin) {
    const auto fraction = std::midpoint(shell.innerMassFraction, shell.outerMassFraction);
    auto state = hydrostatic::evaluateMaterialState({shell.components,
                                                     fraction,
                                                     pressurePascals,
                                                     shell.temperatureKelvin,
                                                     {},
                                                     specificEntropyJoulesPerKilogramKelvin});
    if (!state) {
        return std::unexpected(std::format("Initial isentrope at q=[{},{}], {} Pa, {} J/(kg K). {}",
                                           shell.innerMassFraction, shell.outerMassFraction, pressurePascals,
                                           specificEntropyJoulesPerKilogramKelvin, state.error().reason));
    }
    return std::move(*state);
}

std::array<double, 3> volumes(double innerMeters, double thicknessMeters) {
    const double outerMeters = innerMeters + thicknessMeters;
    const double factor = hydrostatic::sphereVolumeFactor * thicknessMeters;
    return {factor * innerMeters * innerMeters, factor * innerMeters * outerMeters, factor * outerMeters * outerMeters};
}

// The mass polynomial in thickness has nonnegative coefficients and a positive cubic term.
// Keeping only that term provides an upper bracket even for a thick central shell.
double solveThicknessMeters(double innerMeters, double massKilograms, const Column& column) {
    const auto& densities = column.densityKilogramsPerCubicMeter;
    double lower = 0;
    double upper = 2 * std::cbrt(massKilograms / (hydrostatic::sphereVolumeFactor * densities.back()));
    if (!std::isnormal(upper)) {
        return 0;
    }
    while (true) {
        const double middle = std::midpoint(lower, upper);
        if (middle == lower || middle == upper) {
            return middle;
        }
        const auto parts = volumes(innerMeters, middle);
        if (std::inner_product(parts.begin(), parts.end(), densities.begin(), 0.) < massKilograms) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
}

std::expected<void, std::string> expandShell(RadialShell& shell, Column& column,
                                             double specificEntropyJoulesPerKilogramKelvin) {
    const double prescribedKilograms = world::componentMassKilograms(shell.components);
    for (std::size_t part = shell.innerRadiusMeters == 0 ? 2 : 0; part < 3; ++part) {
        const auto state = material(shell, column.pressurePascals[part], specificEntropyJoulesPerKilogramKelvin);
        if (!state) {
            return std::unexpected(state.error());
        }
        column.densityKilogramsPerCubicMeter[part] = state->densityKilogramsPerCubicMeter;
        column.specificEnergyJoulesPerKilogram[part] = state->internalEnergyJoules / prescribedKilograms;
    }
    const double thicknessMeters = solveThicknessMeters(shell.innerRadiusMeters, prescribedKilograms, column);
    shell.outerRadiusMeters = shell.innerRadiusMeters + thicknessMeters;
    const auto parts = volumes(shell.innerRadiusMeters, thicknessMeters);
    shell.volumeCubicMeters = std::accumulate(parts.begin(), parts.end(), 0.);
    for (std::size_t part = 0; part < 3; ++part) {
        column.massKilograms[part] = parts[part] * column.densityKilogramsPerCubicMeter[part];
    }
    shell.internalEnergyJoules = std::inner_product(column.massKilograms.begin(), column.massKilograms.end(),
                                                    column.specificEnergyJoulesPerKilogram.begin(), 0.);
    const double measuredKilograms = std::accumulate(column.massKilograms.begin(), column.massKilograms.end(), 0.);
    if (!(shell.outerRadiusMeters > shell.innerRadiusMeters && std::isfinite(shell.outerRadiusMeters) &&
          std::isnormal(shell.volumeCubicMeters) && std::isfinite(shell.internalEnergyJoules) &&
          std::abs(measuredKilograms - prescribedKilograms) <=
              hydrostatic::relativeLayerVolumeTolerance * prescribedKilograms)) {
        return std::unexpected(std::format("Unresolved isentropic shell q=[{},{}] with {} kg, expected {} kg",
                                           shell.innerMassFraction, shell.outerMassFraction, measuredKilograms,
                                           prescribedKilograms));
    }
    return {};
}
} // namespace

std::expected<void, std::string> expand(hydrostatic::RadialSolution& radial, std::span<Column> columns,
                                        double specificEntropyJoulesPerKilogramKelvin) {
    world::CompensatedSum enclosed, volume, energy;
    radial.radiusMeters = 0;
    for (std::size_t index = 0; index < columns.size(); ++index) {
        auto& shell = radial.shells[index];
        auto& column = columns[index];
        shell.innerRadiusMeters = radial.radiusMeters;
        column.enclosedKilograms = combined(enclosed);
        if (auto result = expandShell(shell, column, specificEntropyJoulesPerKilogramKelvin); !result) {
            return result;
        }
        radial.radiusMeters = shell.outerRadiusMeters;
        accumulate(enclosed, world::componentMassKilograms(shell.components));
        accumulate(volume, shell.volumeCubicMeters);
        accumulate(energy, shell.internalEnergyJoules);
    }
    radial.volumeCubicMeters = combined(volume);
    radial.internalEnergyJoules = combined(energy);
    if (!std::isfinite(radial.internalEnergyJoules) || !std::isnormal(radial.volumeCubicMeters)) {
        return std::unexpected("Unrepresentable initial volume or energy");
    }
    return {};
}

std::expected<void, std::string> checkProfile(hydrostatic::RadialSolution& radial, std::span<const Column> columns,
                                              double specificEntropyJoulesPerKilogramKelvin) {
    for (std::size_t index = 0; index < columns.size(); ++index) {
        auto& shell = radial.shells[index];
        auto inner = material(shell, shell.innerPressurePascals, specificEntropyJoulesPerKilogramKelvin);
        if (!inner) {
            return std::unexpected(inner.error());
        }
        shell.pressurePascals = halfMassPressurePascals(shell, columns[index]);
        if (!(shell.outerPressurePascals < shell.pressurePascals &&
              shell.pressurePascals < shell.innerPressurePascals)) {
            return std::unexpected(std::format("Unresolved half-mass pressure in shell {}", index));
        }
        auto middle = material(shell, shell.pressurePascals, specificEntropyJoulesPerKilogramKelvin);
        if (!middle) {
            return std::unexpected(middle.error());
        }
        shell.temperatureKelvin = middle->temperatureKelvin;
    }
    return {};
}
} // namespace derivean::simulation::initialEquilibrium

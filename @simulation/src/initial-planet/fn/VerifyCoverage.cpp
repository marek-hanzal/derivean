#include "initial-planet/fn/VerifyCoverage.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/PhaseBranches.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/fn/InitialPlanet.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <new>
#include <stdexcept>

namespace derivean::simulation::initialPlanet {
namespace {
constexpr unsigned maximumDoublings = 6;

double pressureLimitPascals(Parameters parameters) {
    const auto iron = thermodynamics::ironLaw().maximumPressurePascals;
    const auto silicate = thermodynamics::forsteriteLaw().maximumPressurePascals;
    if (parameters.ironMassFraction == 0) {
        return silicate;
    }
    return parameters.silicateMassFraction == 0 ? iron : std::min(iron, silicate);
}

std::string location(std::size_t selectedCount, std::size_t checkCount) {
    return std::format("Year-zero coverage, selected {} shells, check {} shells", selectedCount, checkCount);
}

std::string describeFailure(const hydrostatic::RadialError& error) {
    const bool unsupported =
        error.materialError && error.materialError->failure == thermodynamics::ThermodynamicFailure::unsupportedState;
    auto reason =
        std::format("{} at q=[{}, {}], sweep {}. {}", unsupported ? "unsupported material" : "inconclusive",
                    error.innerMassFraction, error.outerMassFraction, error.diagnostics.iterations, error.reason);
    if (error.pressurePascals > 0) {
        reason += std::format(", {} Pa", error.pressurePascals);
    }
    if (error.temperatureKelvin > 0 && std::isfinite(error.temperatureKelvin)) {
        reason += std::format(", {} K", error.temperatureKelvin);
    }
    if (error.materialError) {
        for (const auto component : error.materialError->components) {
            reason += std::format(", component {}", component);
        }
    }
    return reason;
}

std::string centralState(const hydrostatic::RadialInput& input, const hydrostatic::RadialSolution& solution) {
    const auto& layer = input.layers.front();
    const auto center = hydrostatic::evaluateMaterialState({solution.shells.front().components,
                                                            0,
                                                            solution.centralPressurePascals,
                                                            layer.temperatureKelvin,
                                                            {},
                                                            layer.specificEntropyJoulesPerKilogramKelvin});
    return std::format("q=0, {} Pa, {}", solution.centralPressurePascals,
                       center ? std::format("{} K", center->temperatureKelvin) : center.error().reason);
}
} // namespace

std::expected<void, std::string> verifyCoverage(Parameters parameters,
                                                const hydrostatic::RadialSolution& selected) try {
    const auto selectedCount = selected.shells.size();
    auto input = prepare(parameters, selectedCount);
    if (!input) {
        return std::unexpected(input.error().reason);
    }
    const double limit = pressureLimitPascals(parameters);
    double previousPressure = selected.centralPressurePascals;
    if (!(previousPressure > 0 && previousPressure <= limit) ||
        selected.massKilograms != world::componentMassKilograms(input->inventory)) {
        return std::unexpected(std::format("Invalid selected {} shells at q=0, {} Pa, {} kg", selectedCount,
                                           previousPressure, selected.massKilograms));
    }

    auto count = selectedCount;
    double previousChange = 0;
    for (unsigned doubling = 1; doubling <= maximumDoublings; ++doubling) {
        if (count > std::numeric_limits<std::uint32_t>::max() / 2) {
            return std::unexpected(std::format("{} inconclusive, doubling exceeds addressable shell count",
                                               location(selectedCount, count)));
        }
        count *= 2;
        input->layers.front().shellCount = count;
        const auto check = hydrostatic::solveRadial(*input);
        if (!check) {
            return std::unexpected(
                std::format("{} {}", location(selectedCount, count), describeFailure(check.error())));
        }
        const double pressure = check->centralPressurePascals;
        const double change = std::abs(pressure - previousPressure);
        const double margin = limit - pressure;
        // If successive changes continue to halve, their remaining sum is at most the last change.
        // Keep the iteration tolerance separate from this conditional estimate (docs/initial-planet.md).
        const double numericalAllowance = input->relativeTolerance * pressure;
        const bool contracting = change <= previousChange / 2 && margin > change + numericalAllowance;
        // Two unresolved changes need a full iteration allowance for each of spatial and solver error.
        const bool atIterationScale = previousChange <= input->relativeTolerance * previousPressure &&
                                      change <= numericalAllowance && margin > 2 * numericalAllowance;
        if (doubling >= 2 && (contracting || atIterationScale)) {
            return {};
        }
        if (doubling == maximumDoublings) {
            return std::unexpected(std::format("{} inconclusive at {} after {} doublings, changes {} and {} Pa, margin "
                                               "{} Pa, iteration allowance {} Pa",
                                               location(selectedCount, count), centralState(*input, *check), doubling,
                                               previousChange, change, margin, numericalAllowance));
        }
        previousPressure = pressure;
        previousChange = change;
    }
    return std::unexpected("Year-zero coverage inconclusive");
} catch (const std::bad_alloc&) {
    return std::unexpected("Year-zero coverage allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Year-zero coverage exceeds storage capacity");
}

std::expected<void, std::string> verifyProfileCoverage(const hydrostatic::RadialInput& input,
                                                       const hydrostatic::RadialSolution& profile) {
    if (input.layers.size() != 1 || !input.layers.front().specificEntropyJoulesPerKilogramKelvin ||
        profile.shells.empty() || profile.shells.size() != input.layers.front().shellCount ||
        profile.massKilograms != world::componentMassKilograms(input.inventory) ||
        profile.shells.back().outerPressurePascals != 0) {
        return std::unexpected("S07 reference requires one isentropic inventory and a free surface");
    }
    // Only the S06 diagnostic has a sequence of midpoint refinements. Check this profile at
    // its actual pressures, including the center. Comparing unlike grids would mix two errors.
    double previous = profile.centralPressurePascals;
    for (const auto& shell : profile.shells) {
        if (!(shell.innerPressurePascals == previous && previous > shell.pressurePascals &&
              shell.pressurePascals > shell.outerPressurePascals && shell.outerPressurePascals >= 0)) {
            return std::unexpected(std::format("S07 reference pressure mismatch at q={}, {} Pa, expected {} Pa",
                                               shell.innerMassFraction, shell.innerPressurePascals, previous));
        }
        auto request = hydrostatic::shellRequest(shell, input.layers.front());
        const auto middle = hydrostatic::evaluateMaterialState(request);
        if (!middle || shell.temperatureKelvin != middle->temperatureKelvin) {
            return std::unexpected(
                std::format("S07 reference at q={}, {} Pa, {} K. {}", request.enclosedMassFraction,
                            request.pressurePascals, shell.temperatureKelvin,
                            middle ? std::format("Expected {} K", middle->temperatureKelvin) : middle.error().reason));
        }
        request.enclosedMassFraction = shell.innerMassFraction;
        request.pressurePascals = previous;
        if (const auto face = hydrostatic::evaluateMaterialState(request); !face) {
            return std::unexpected(std::format("S07 reference at q={}, {} Pa. {}", shell.innerMassFraction, previous,
                                               face.error().reason));
        }
        previous = shell.outerPressurePascals;
    }
    return {};
}
} // namespace derivean::simulation::initialPlanet

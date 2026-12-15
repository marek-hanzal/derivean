#include "initial-equilibrium/fn/Solve.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-equilibrium-column/fn/Expand.hpp"
#include "initial-equilibrium-pressure/fn/Integrate.hpp"
#include "initial-equilibrium-tangent/constant/MaximumTangentNodeCount.hpp"
#include "initial-equilibrium/fn/Project.hpp"
#include "initial-equilibrium/fn/Relax.hpp"
#include "initial-planet/fn/InitialPlanet.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>

namespace derivean::simulation::initialEquilibrium {
namespace {
// A closed triangular sphere has two more vertices than half its face count.
// Each shell shares those vertices, and the entire mesh shares one central vertex.
bool fitsTangent(std::size_t shellCount, unsigned surfaceRefinements) {
    std::size_t halfFaceCount = 10;
    while (surfaceRefinements > 0) {
        if (halfFaceCount > maximumTangentNodeCount / 4) {
            return false;
        }
        halfFaceCount *= 4;
        --surfaceRefinements;
    }
    return shellCount <= (maximumTangentNodeCount - 1) / (halfFaceCount + 2);
}

std::expected<bool, std::string> weigh(hydrostatic::RadialSolution& radial, std::span<Column> columns,
                                       double tolerance) {
    auto& diagnostics = radial.diagnostics;
    diagnostics.maximumRelativePressureError = 0;
    world::CompensatedSum pressure, bindingEnergy, pressureIntegral;
    bool converged = true;
    for (std::size_t remaining = columns.size(); remaining > 0; --remaining) {
        auto& shell = radial.shells[remaining - 1];
        auto& column = columns[remaining - 1];
        const auto load = integrate(shell, column);
        shell.outerPressurePascals = combined(pressure);
        accumulate(pressure, load.risePascals);
        shell.innerPressurePascals = combined(pressure);
        accumulate(bindingEnergy, load.bindingEnergyJoules);
        for (std::size_t part = remaining == 1 ? 2 : 0; part < 3; ++part) {
            const double target = shell.outerPressurePascals + load.meanRisePascals[part];
            auto& current = column.pressurePascals[part];
            if (!(shell.outerPressurePascals < target && target < shell.innerPressurePascals &&
                  std::isfinite(shell.innerPressurePascals))) {
                return std::unexpected(
                    std::format("Unresolved initial column pressure in shell {} part {}", remaining - 1, part));
            }
            const double relativeError = std::abs(current - target) / target;
            diagnostics.maximumRelativePressureError =
                std::max(diagnostics.maximumRelativePressureError, relativeError);
            accumulate(pressureIntegral,
                       current * column.massKilograms[part] / column.densityKilogramsPerCubicMeter[part]);
            if (relativeError > tolerance) {
                converged = false;
            }
        }
    }
    radial.centralPressurePascals = combined(pressure);
    radial.gravitationalEnergyJoules = combined(bindingEnergy);
    diagnostics.surfacePressurePascals = radial.shells.back().outerPressurePascals;
    // The global virial checks the same angularly averaged density as the radial pressure.
    // The gravitational energy of the actual faceted shape belongs to S05.
    diagnostics.maximumRelativeBalanceError =
        std::abs(3 * combined(pressureIntegral) + radial.gravitationalEnergyJoules) /
        std::abs(radial.gravitationalEnergyJoules);
    if (!(std::isfinite(diagnostics.maximumRelativeBalanceError) && radial.gravitationalEnergyJoules < 0)) {
        return std::unexpected("Invalid binding energy or pressure integral at initialization");
    }
    if (converged && diagnostics.maximumRelativeBalanceError <= tolerance) {
        return true;
    }
    for (std::size_t index = 0; index < columns.size(); ++index) {
        const auto& shell = radial.shells[index];
        auto& column = columns[index];
        const auto load = integrate(shell, column);
        for (std::size_t part = index == 0 ? 2 : 0; part < 3; ++part) {
            column.pressurePascals[part] = shell.outerPressurePascals + load.meanRisePascals[part];
        }
    }
    return false;
}
} // namespace

std::expected<Solution, std::string> solve(initialPlanet::Parameters parameters, std::size_t shellCount,
                                           unsigned surfaceRefinements, double emptyMarginMeters,
                                           std::stop_token cancellation, const motion::GravityBatch& runBatch) try {
    if (cancellation.stop_requested()) {
        return std::unexpected("Initial equilibrium cancelled");
    }
    if (!fitsTangent(shellCount, surfaceRefinements)) {
        return std::unexpected(std::format("Initial equilibrium with {} shells at refinement {} exceeds the dense "
                                           "solver limit of {} shared vertices",
                                           shellCount, surfaceRefinements, maximumTangentNodeCount));
    }
    if (!std::isfinite(emptyMarginMeters) || emptyMarginMeters < 0) {
        return std::unexpected("Invalid initial equilibrium empty margin");
    }
    auto input = initialPlanet::prepare(parameters, shellCount);
    if (!input) {
        return std::unexpected(std::move(input.error().reason));
    }
    auto initial = hydrostatic::initializeRadial(std::move(*input));
    if (!initial) {
        return std::unexpected(std::move(initial.error().reason));
    }
    const auto& configuration = initial->input;
    if (configuration.layers.size() != 1 || !configuration.layers.front().specificEntropyJoulesPerKilogramKelvin) {
        return std::unexpected("Initial equilibrium requires one isentropic layer");
    }
    const double entropy = *configuration.layers.front().specificEntropyJoulesPerKilogramKelvin;
    auto& radial = initial->solution;
    std::vector<Column> columns(shellCount);
    for (std::size_t index = 0; index < shellCount; ++index) {
        columns[index].pressurePascals.fill(radial.shells[index].pressurePascals);
    }
    auto& diagnostics = radial.diagnostics;
    while (diagnostics.iterations < configuration.maximumIterations) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Initial equilibrium cancelled");
        }
        ++diagnostics.iterations;
        if (auto expanded = expand(radial, columns, entropy); !expanded) {
            return std::unexpected(std::move(expanded.error()));
        }
        auto balanced = weigh(radial, columns, configuration.relativeTolerance);
        if (!balanced) {
            return std::unexpected(std::move(balanced.error()));
        }
        if (*balanced) {
            if (auto covered = checkProfile(radial, columns, entropy); !covered) {
                return std::unexpected(std::move(covered.error()));
            }
            auto solution = project(std::move(radial), columns, surfaceRefinements, emptyMarginMeters);
            if (!solution) {
                return solution;
            }
            auto relaxed =
                relax(*solution, entropy, emptyMarginMeters, configuration.relativeTolerance, cancellation, runBatch);
            if (!relaxed) {
                return std::unexpected(std::move(relaxed.error()));
            }
            return solution;
        }
    }
    return std::unexpected(std::format(
        "Initial equilibrium failed after {} iterations, pressure error {}, virial error {}", diagnostics.iterations,
        diagnostics.maximumRelativePressureError, diagnostics.maximumRelativeBalanceError));
} catch (const std::bad_alloc&) {
    return std::unexpected("Initial equilibrium allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Initial equilibrium exceeds storage capacity");
}
} // namespace derivean::simulation::initialEquilibrium

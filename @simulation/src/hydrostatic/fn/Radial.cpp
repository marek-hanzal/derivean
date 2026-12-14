#include "hydrostatic/fn/Radial.hpp"
#include "hydrostatic/fn/PhaseBranches.hpp"
#include "hydrostatic/fn/ShellMaterial.hpp"
#include "hydrostatic/fn/ShellMechanics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
RadialError shellError(const RadialShell& shell, RadialDiagnostics diagnostics, std::string reason,
                       RadialFailure failure = RadialFailure::numericalFailure) {
    return {failure,
            std::move(reason),
            shell.innerMassFraction,
            shell.outerMassFraction,
            shell.pressurePascals,
            shell.temperatureKelvin,
            diagnostics};
}

std::expected<void, RadialError> integrateVolume(RadialIteration& iteration, std::span<ShellTrial> trials) {
    auto& solution = iteration.solution;
    auto& diagnostics = solution.diagnostics;
    world::CompensatedSum mass;
    world::CompensatedSum volume;
    world::CompensatedSum internalEnergy;
    world::CompensatedSum gravitationalEnergy;
    double radiusMeters = 0;
    std::size_t index = 0;
    for (const auto& layer : iteration.input.layers) {
        if (layer.shellCount > solution.shells.size() - index) {
            return std::unexpected(RadialError{RadialFailure::invalidInput, "Radial layer size changed"});
        }
        for (std::size_t offset = 0; offset < layer.shellCount; ++offset, ++index) {
            auto& shell = solution.shells[index];
            const double kilograms = world::componentMassKilograms(shell.components);
            const auto request = shellRequest(shell, layer);
            if (request.constraints.internalEnergyJoules && !std::isfinite(*request.constraints.internalEnergyJoules)) {
                return std::unexpected(shellError(shell, diagnostics, "Unrepresentable energy constraint in J"));
            }
            auto material = evaluateShellMaterial(iteration, shell, request);
            if (!material) {
                return std::unexpected(std::move(material.error()));
            }
            if (request.specificEntropyJoulesPerKilogramKelvin) {
                shell.temperatureKelvin = *material->temperatureKelvin;
            }

            // A constrained equilibrium can lie off the trial isobar. Both half-shell checks must
            // use the actual material pressure, while the next trial still comes from gravity.
            if (material->pressurePascals) {
                if (!(*material->pressurePascals > 0) || !std::isfinite(*material->pressurePascals)) {
                    return std::unexpected(shellError(shell, diagnostics, "Invalid occupied material pressure in Pa"));
                }
                shell.pressurePascals = *material->pressurePascals;
            }
            shell.volumeCubicMeters = kilograms * material->specificVolumeCubicMetersPerKilogram;
            shell.internalEnergyJoules = kilograms * material->specificInternalEnergyJoulesPerKilogram;
            if (!(shell.volumeCubicMeters > 0) || !std::isfinite(shell.volumeCubicMeters) ||
                !std::isfinite(shell.internalEnergyJoules)) {
                return std::unexpected(shellError(shell, diagnostics, "Invalid shell volume in m³ or energy in J"));
            }
            world::accumulate(volume, shell.volumeCubicMeters);
            world::accumulate(internalEnergy, shell.internalEnergyJoules);
            shell.innerRadiusMeters = radiusMeters;
            radiusMeters = std::cbrt(world::combined(volume) / sphereVolumeFactor);
            shell.outerRadiusMeters = radiusMeters;
            if (!(radiusMeters > shell.innerRadiusMeters) || !std::isfinite(radiusMeters)) {
                return std::unexpected(shellError(shell, diagnostics, "Unresolvable shell radius in m"));
            }
            trials[index] = {world::combined(mass), 0, &layer, material->differentPhase};
            world::accumulate(mass, kilograms);
            world::accumulate(gravitationalEnergy, shellEnergyJoules(shell.innerRadiusMeters, radiusMeters,
                                                                     trials[index].interiorMassKilograms, kilograms));
        }
    }
    if (index != solution.shells.size()) {
        return std::unexpected(RadialError{RadialFailure::invalidInput, "Incomplete radial profile"});
    }
    solution.volumeCubicMeters = world::combined(volume);
    solution.radiusMeters = radiusMeters;
    solution.internalEnergyJoules = world::combined(internalEnergy);
    solution.gravitationalEnergyJoules = world::combined(gravitationalEnergy);
    if (!std::isfinite(solution.internalEnergyJoules) || !std::isfinite(solution.gravitationalEnergyJoules) ||
        !(solution.gravitationalEnergyJoules < 0)) {
        return std::unexpected(shellError(solution.shells.back(), diagnostics, "Invalid total energy in J"));
    }
    return {};
}

std::expected<bool, RadialError> integratePressure(RadialIteration& iteration, std::span<ShellTrial> trials) {
    auto& solution = iteration.solution;
    auto& diagnostics = solution.diagnostics;
    world::CompensatedSum pressure;
    double maximumPressureError = 0;
    double maximumBalanceError = 0;
    const RadialShell* worst = &solution.shells.back();
    bool interior = true;
    for (std::size_t index = solution.shells.size(); index > 0; --index) {
        auto& shell = solution.shells[index - 1];
        const double inner = shell.innerRadiusMeters;
        const double outer = shell.outerRadiusMeters;
        const double kilograms = world::componentMassKilograms(shell.components);
        const double density = kilograms / shell.volumeCubicMeters;
        const double interiorMass = trials[index - 1].interiorMassKilograms;
        const double ratio = inner / outer;
        const double middle = outer * std::cbrt((1 + ratio * ratio * ratio) / 2);
        const double halfVolume = shell.volumeCubicMeters / 2;
        const double rise = pressureRisePascals(inner, outer, interiorMass, shell.volumeCubicMeters, density);
        const double firstRise = pressureRisePascals(inner, middle, interiorMass, halfVolume, density);
        const double lastRise = pressureRisePascals(middle, outer, interiorMass + kilograms / 2, halfVolume, density);

        shell.outerPressurePascals = world::combined(pressure);
        world::accumulate(pressure, rise);
        shell.innerPressurePascals = world::combined(pressure);
        const double target = shell.outerPressurePascals + lastRise;
        if (!(inner < middle && middle < outer && shell.outerPressurePascals < target &&
              target < shell.innerPressurePascals && std::isfinite(shell.innerPressurePascals) &&
              std::isfinite(firstRise) && firstRise > 0)) {
            return std::unexpected(shellError(shell, diagnostics, "Unresolvable shell pressure or midpoint"));
        }

        // Test the actual material state against both half-shell balances, including the free face.
        const double pressureError = std::abs(shell.pressurePascals - target) / target;
        const double balanceError = std::max(
            std::abs((shell.innerPressurePascals - shell.pressurePascals) - firstRise) / shell.innerPressurePascals,
            std::abs((shell.pressurePascals - shell.outerPressurePascals) - lastRise) / target);
        const bool inside =
            shell.outerPressurePascals < shell.pressurePascals && shell.pressurePascals < shell.innerPressurePascals;
        if ((interior && !inside) ||
            std::max(pressureError, balanceError) > std::max(maximumPressureError, maximumBalanceError)) {
            worst = &shell;
        }
        interior = interior && inside;
        maximumPressureError = std::max(maximumPressureError, pressureError);
        maximumBalanceError = std::max(maximumBalanceError, balanceError);
        trials[index - 1].targetPressurePascals = target;
    }
    solution.centralPressurePascals = world::combined(pressure);
    diagnostics.surfacePressurePascals = solution.shells.back().outerPressurePascals;
    diagnostics.maximumRelativePressureError = maximumPressureError;
    diagnostics.maximumRelativeBalanceError = maximumBalanceError;
    const double tolerance = iteration.input.relativeTolerance;
    if (interior && diagnostics.surfacePressurePascals == 0 && diagnostics.relativeMassError <= tolerance &&
        diagnostics.maximumRelativeComponentMassError <= tolerance && maximumPressureError <= tolerance &&
        maximumBalanceError <= tolerance) {
        if (auto coverage = checkInteriorFaces(iteration, trials); !coverage) {
            return std::unexpected(std::move(coverage.error()));
        }
        return checkPhaseBranches(iteration, trials);
    }
    if (diagnostics.iterations >= iteration.input.maximumIterations) {
        return std::unexpected(shellError(*worst, diagnostics,
                                          "Radial equilibrium did not converge within the iteration limit",
                                          RadialFailure::iterationLimit));
    }
    for (std::size_t index = 0; index < trials.size(); ++index) {
        solution.shells[index].pressurePascals = trials[index].targetPressurePascals;
    }
    return false;
}

std::expected<bool, RadialError> sweep(RadialIteration& iteration) try {
    if (iteration.solution.shells.empty() || !iteration.input.material) {
        return std::unexpected(RadialError{RadialFailure::invalidInput, "Uninitialized radial iteration"});
    }
    ++iteration.solution.diagnostics.iterations;
    std::vector<ShellTrial> trials(iteration.solution.shells.size());
    auto result = integrateVolume(iteration, trials).and_then([&] {
        return integratePressure(iteration, trials);
    });
    if (!result && iteration.phaseReference && result.error().materialError &&
        result.error().materialError->failure == thermodynamics::ThermodynamicFailure::unsupportedState) {
        // An auxiliary branch leaving coverage supplies no second admissible equilibrium.
        return finishBranchTrial(iteration);
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected(RadialError{RadialFailure::numericalFailure, "Radial sweep allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(RadialError{RadialFailure::numericalFailure, "Radial sweep exceeds storage capacity"});
}
} // namespace

std::expected<bool, RadialError> iterateRadial(RadialIteration& iteration) {
    if (iteration.error) {
        return std::unexpected(*iteration.error);
    }
    if (iteration.converged) {
        return true;
    }
    const auto result = sweep(iteration);
    if (!result) {
        iteration.error = result.error();
    } else {
        iteration.converged = *result;
    }
    return result;
}

std::expected<RadialSolution, RadialError> solveRadial(RadialInput input) {
    auto iteration = initializeRadial(std::move(input));
    if (!iteration) {
        return std::unexpected(std::move(iteration.error()));
    }
    while (!iteration->converged) {
        if (auto result = iterateRadial(*iteration); !result) {
            return std::unexpected(std::move(result.error()));
        }
    }
    return std::move(iteration->solution);
}
} // namespace derivean::simulation::hydrostatic

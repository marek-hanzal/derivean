#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/MixtureConstituentMasses.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::mixtureRadialCooling {

namespace {

[[nodiscard]] std::optional<double> prepareTemperatureResponse(
    std::span<const MixtureCoolingShell> shells, std::span<MixtureCoolingIteration> iteration,
    double surfaceResistance, double emissivity, double stepSeconds
) noexcept {
    double inwardResponse = 0.0;
    double inwardUnforcedTemperatureKelvin = 0.0;
    // Eliminate the inward neighbor from the linear temperature response to enthalpy.
    // The local temperature slope is zero during an isothermal phase change.
    for (std::size_t count = shells.size(); count > 0U; --count) {
        const std::size_t shellIndex = count - 1U;
        const auto& shell = shells[shellIndex];
        auto& trial = iteration[shellIndex];
        const double slope = trial.equilibrium.temperatureSlopeKelvinPerJoule;
        const double unforcedLocal = trial.equilibrium.temperatureKelvin - slope * trial.trialChangeJoulesPerSquareMeter;
        const double stepResponse = stepSeconds * slope;
        const double inwardConductance = shell.inwardConductanceWattsPerSquareMeterKelvin;
        const double effectiveConductance = inwardConductance / (1.0 + inwardConductance * inwardResponse);
        trial.inwardHeatingAtReferenceWattsPerSquareMeter = effectiveConductance *
            (inwardUnforcedTemperatureKelvin - unforcedLocal);
        trial.uncoupledFraction = 1.0 / (1.0 + stepResponse * effectiveConductance);
        trial.outwardFluxResponseSquareMeterKelvinsPerWatt = stepResponse * trial.uncoupledFraction;
        trial.unforcedTemperatureKelvin = unforcedLocal + trial.outwardFluxResponseSquareMeterKelvinsPerWatt *
            trial.inwardHeatingAtReferenceWattsPerSquareMeter;
        inwardUnforcedTemperatureKelvin = trial.unforcedTemperatureKelvin;
        inwardResponse = trial.outwardFluxResponseSquareMeterKelvinsPerWatt;
    }
    const double surfaceAvailable = iteration.front().unforcedTemperatureKelvin;
    if (!std::isfinite(surfaceAvailable) || surfaceAvailable < 0.0) {
        return std::nullopt;
    }
    return radiatingSurface::solveRadiatingSurfaceTemperature(surfaceAvailable,
        surfaceResistance + iteration.front().outwardFluxResponseSquareMeterKelvinsPerWatt, emissivity);
}

[[nodiscard]] std::optional<bool> confirmEnthalpyTransfers(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    std::span<const MixtureCoolingShell> shells, std::span<MixtureCoolingIteration> iteration,
    double radiativeFluxWattsPerSquareMeter, double stepSeconds
) noexcept {
    constexpr double temperatureTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    bool converged = true;
    double outwardFlux = radiativeFluxWattsPerSquareMeter;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        auto& trial = iteration[shellIndex];
        const double modelTemperature = trial.unforcedTemperatureKelvin -
            trial.outwardFluxResponseSquareMeterKelvinsPerWatt * outwardFlux;
        // Solve for net storage before propagating the common face flux. This avoids
        // subtracting neighboring temperatures across extremely conductive thin shells.
        const double netHeating = (trial.inwardHeatingAtReferenceWattsPerSquareMeter - outwardFlux) * trial.uncoupledFraction;
        trial.trialChangeJoulesPerSquareMeter = stepSeconds * netHeating;
        outwardFlux += netHeating;
        const double enthalpy = shell.initialEnthalpyJoulesPerSquareMeter +
            (shell.enthalpyChangeJoulesPerSquareMeter + trial.trialChangeJoulesPerSquareMeter);
        if (enthalpy != trial.evaluatedEnthalpyJoulesPerSquareMeter) {
            const auto equilibrium = mixtureCooling::equilibrateMixtureEnthalpy(enthalpyTable,
                mixtureCooling::mixtureConstituentMasses(shell.constituentsPerSquareMeter), enthalpy,
                trial.equilibrium.upperEnthalpyKnotIndex);
            if (!equilibrium) {
                return std::nullopt;
            }
            trial.evaluatedEnthalpyJoulesPerSquareMeter = enthalpy;
            trial.equilibrium = *equilibrium;
        }
        const double confirmedTemperature = trial.equilibrium.temperatureKelvin;
        converged &= std::abs(confirmedTemperature - modelTemperature) <=
            temperatureTolerance * std::max(1.0, std::abs(confirmedTemperature));
    }
    return converged;
}

} // namespace

std::optional<double> advanceMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    std::span<MixtureCoolingShell> shells, std::span<MixtureCoolingIteration> iteration,
    double surfaceResistanceSquareMeterKelvinsPerWatt, double emissivity, double stepSeconds
) noexcept {
    constexpr int maximumIterations = 2 * std::numeric_limits<double>::digits;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        auto& trial = iteration[shellIndex];
        trial.trialChangeJoulesPerSquareMeter = 0.0;
        trial.evaluatedEnthalpyJoulesPerSquareMeter = shell.initialEnthalpyJoulesPerSquareMeter + shell.enthalpyChangeJoulesPerSquareMeter;
        trial.equilibrium = shell.equilibrium;
    }
    for (int attempt = 0; attempt < maximumIterations; ++attempt) {
        const auto surfaceTemperature = prepareTemperatureResponse(
            shells, iteration, surfaceResistanceSquareMeterKelvinsPerWatt, emissivity, stepSeconds);
        if (!surfaceTemperature) {
            return std::nullopt;
        }
        const double outgoingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, *surfaceTemperature, 0.0);
        const auto converged = confirmEnthalpyTransfers(enthalpyTable, shells, iteration, outgoingFlux, stepSeconds);
        if (!converged) {
            return std::nullopt;
        }
        if (*converged) {
            for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
                auto& shell = shells[shellIndex];
                const auto& trial = iteration[shellIndex];
                shell.enthalpyChangeJoulesPerSquareMeter += trial.trialChangeJoulesPerSquareMeter;
                shell.equilibrium = trial.equilibrium;
            }
            return surfaceTemperature;
        }
    }
    return std::nullopt;
}

} // namespace derivean::simulation::mixtureRadialCooling

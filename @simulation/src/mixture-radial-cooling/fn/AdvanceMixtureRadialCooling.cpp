#include "mixture-radial-cooling/fn/AdvanceMixtureRadialCooling.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingBranch.hpp"
#include "radiating-surface/fn/SolveRadiatingSurfaceTemperature.hpp"
#include "thermal-convection/fn/SuperadiabaticTemperatureDifference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <new>

namespace derivean::simulation::mixtureRadialCooling {

namespace {

[[nodiscard]] bool hasOutwardConvection(const MixtureCoolingShell& shell, double convectiveConductance,
                                        std::span<const MixtureCoolingIteration> iteration,
                                        std::size_t shellIndex) noexcept {
    if (convectiveConductance == 0.0 || shellIndex + 1U >= iteration.size()) {
        return false;
    }
    const double ratio = shell.inwardAdiabaticTemperatureRiseRatio;
    return ratio == 0.0 || thermalConvection::positiveSuperadiabaticDifferenceKelvin(
                               iteration[shellIndex].equilibrium.temperatureKelvin,
                               iteration[shellIndex + 1U].equilibrium.temperatureKelvin, ratio) > 0.0;
}

template <typename Shell>
[[nodiscard]] std::optional<double> prepareTemperatureResponse(
    std::span<const MixtureCoolingShell> geometry, std::span<Shell> shells,
    std::span<MixtureCoolingIteration> iteration, double surfaceResistance, double emissivity, double stepSeconds,
    double absorbedPowerWattsPerSquareMeter, bool includeConvection) noexcept {
    double inwardResponse = 0.0;
    double inwardUnforcedTemperatureKelvin = 0.0;
    // Eliminate the inward neighbor from the linear temperature response to enthalpy.
    // The local temperature slope is zero during an isothermal phase change.
    for (std::size_t count = shells.size(); count > 0U; --count) {
        const std::size_t shellIndex = count - 1U;
        const auto& shell = geometry[shellIndex];
        auto& trial = iteration[shellIndex];
        const double slope = trial.equilibrium.temperatureSlopeKelvinPerJoule;
        const double unforcedLocal =
            trial.equilibrium.temperatureKelvin - slope * trial.trialChangeJoulesPerSquareMeter;
        const double stepResponse = stepSeconds * slope;
        const double candidateConductance = shells[shellIndex].inwardConvectiveConductanceWattsPerSquareMeterKelvin;
        trial.inwardConvectionActive =
            includeConvection && hasOutwardConvection(shell, candidateConductance, iteration, shellIndex);
        const double convectiveConductance = trial.inwardConvectionActive ? candidateConductance : 0.0;
        const double inwardConductance = shell.inwardConductanceWattsPerSquareMeterKelvin + convectiveConductance;
        const double inwardResponseFactor = 1.0 + inwardConductance * inwardResponse;
        const double effectiveConductance = inwardConductance / inwardResponseFactor;
        // An adiabatically rising parcel expands. The same convective flux must leave the donor and enter the receiver.
        // Pure conduction has no adiabatic correction (docs/credits.md, Magma Ocean Physics).
        const double adiabaticConductance =
            trial.inwardConvectionActive
                ? (convectiveConductance / inwardResponseFactor) * shell.inwardAdiabaticTemperatureRiseRatio
                : 0.0;
        trial.inwardHeatingAtReferenceWattsPerSquareMeter =
            effectiveConductance * (inwardUnforcedTemperatureKelvin - unforcedLocal) -
            adiabaticConductance * unforcedLocal;
        trial.uncoupledFraction = 1.0 / (1.0 + stepResponse * (effectiveConductance + adiabaticConductance));
        trial.outwardFluxResponseSquareMeterKelvinsPerWatt = stepResponse * trial.uncoupledFraction;
        trial.unforcedTemperatureKelvin = unforcedLocal + trial.outwardFluxResponseSquareMeterKelvinsPerWatt *
                                                              trial.inwardHeatingAtReferenceWattsPerSquareMeter;
        inwardUnforcedTemperatureKelvin = trial.unforcedTemperatureKelvin;
        inwardResponse = trial.outwardFluxResponseSquareMeterKelvinsPerWatt;
    }
    const double resistance = surfaceResistance + iteration.front().outwardFluxResponseSquareMeterKelvinsPerWatt;
    return radiatingSurface::solveRadiatingSurfaceTemperature(iteration.front().unforcedTemperatureKelvin +
                                                                  resistance * absorbedPowerWattsPerSquareMeter,
                                                              resistance, emissivity);
}

[[nodiscard]] double initialEnthalpy(std::span<MixtureCoolingShell> shells, std::span<const double>,
                                     std::size_t shellIndex) noexcept {
    return shells[shellIndex].initialEnthalpyJoulesPerSquareMeter;
}

[[nodiscard]] double initialEnthalpy(std::span<CompactMixtureCoolingShell>, std::span<const double> regionalEnthalpy,
                                     std::size_t shellIndex) noexcept {
    return regionalEnthalpy[shellIndex];
}

template <typename Shell>
[[nodiscard]] std::optional<bool> confirmEnthalpyTransfers(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<const MixtureCoolingShell> geometry,
    std::span<Shell> shells, std::span<MixtureCoolingIteration> iteration, std::span<const double> regionalEnthalpy,
    double radiativeFluxWattsPerSquareMeter, double stepSeconds, bool includeConvection) noexcept {
    constexpr double temperatureTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    bool converged = true;
    double outwardFlux = radiativeFluxWattsPerSquareMeter;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        auto& trial = iteration[shellIndex];
        const double fluxTemperatureChange = trial.outwardFluxResponseSquareMeterKelvinsPerWatt * outwardFlux;
        const double modelTemperature = trial.unforcedTemperatureKelvin - fluxTemperatureChange;
        // Solve for net storage before propagating the common face flux. This avoids
        // subtracting neighboring temperatures across extremely conductive thin shells.
        const double netHeating =
            (trial.inwardHeatingAtReferenceWattsPerSquareMeter - outwardFlux) * trial.uncoupledFraction;
        trial.trialChangeJoulesPerSquareMeter = stepSeconds * netHeating;
        outwardFlux += netHeating;
        // Add both changes relative to the reference before recovering the absolute enthalpy.
        const double totalChangeJoulesPerSquareMeter =
            shell.enthalpyChangeJoulesPerSquareMeter + trial.trialChangeJoulesPerSquareMeter;
        const double enthalpy = initialEnthalpy(shells, regionalEnthalpy, shellIndex) + totalChangeJoulesPerSquareMeter;
        if (enthalpy != trial.evaluatedEnthalpyJoulesPerSquareMeter) {
            const auto equilibrium = equilibrateCoolingShell(enthalpyTable, geometry[shellIndex], enthalpy,
                                                             trial.equilibrium.upperEnthalpyKnotIndex);
            if (!equilibrium) {
                return std::nullopt;
            }
            trial.evaluatedEnthalpyJoulesPerSquareMeter = enthalpy;
            trial.equilibrium = *equilibrium;
        }
        const double confirmedTemperature = trial.equilibrium.temperatureKelvin;
        // The solved temperature is a difference. Bound rounding by the magnitudes
        // of both terms and the recovered temperature, including a cool surface.
        const double temperatureScale = std::abs(trial.unforcedTemperatureKelvin) + std::abs(fluxTemperatureChange) +
                                        std::abs(confirmedTemperature);
        // Two successive equilibria can see opposite round-off in the stored enthalpy change.
        // Late in cooling that change is much larger than the enthalpy left in the shell.
        const double storageRoundingKelvin = includeConvection ? 0.0
                                                               : std::numeric_limits<double>::epsilon() *
                                                                     std::abs(totalChangeJoulesPerSquareMeter) *
                                                                     trial.equilibrium.temperatureSlopeKelvinPerJoule;
        converged &= std::abs(confirmedTemperature - modelTemperature) <=
                     temperatureTolerance * std::max(1.0, temperatureScale) + storageRoundingKelvin;
    }
    if (converged && includeConvection) {
        for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
            const double ratio = geometry[shellIndex].inwardAdiabaticTemperatureRiseRatio;
            if (ratio == 0.0 || shells[shellIndex].inwardConvectiveConductanceWattsPerSquareMeterKelvin == 0.0) {
                continue;
            }
            const double outerTemperature = iteration[shellIndex].equilibrium.temperatureKelvin;
            const double innerTemperature = iteration[shellIndex + 1U].equilibrium.temperatureKelvin;
            const double excess =
                thermalConvection::superadiabaticTemperatureDifferenceKelvin(outerTemperature, innerTemperature, ratio);
            // The two branches coincide on the adiabat. A residual that cannot
            // distinguish their signs should not force another linear solve.
            const double tolerance = temperatureTolerance * (innerTemperature + (1.0 + ratio) * outerTemperature);
            if (iteration[shellIndex].inwardConvectionActive ? excess < -tolerance : excess > tolerance) {
                return false;
            }
        }
    }
    return converged;
}

template <typename Shell>
std::optional<double> advanceRadialCooling(const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                           std::span<const MixtureCoolingShell> geometry, std::span<Shell> shells,
                                           std::span<MixtureCoolingIteration> iteration,
                                           std::span<const double> regionalEnthalpy,
                                           double surfaceResistanceSquareMeterKelvinsPerWatt, double emissivity,
                                           double stepSeconds, double absorbedPowerWattsPerSquareMeter,
                                           bool includeConvection) noexcept {
    constexpr int maximumIterations = 2 * std::numeric_limits<double>::digits;
    for (std::size_t shellIndex = 0; shellIndex < shells.size(); ++shellIndex) {
        const auto& shell = shells[shellIndex];
        auto& trial = iteration[shellIndex];
        trial.trialChangeJoulesPerSquareMeter = 0.0;
        trial.evaluatedEnthalpyJoulesPerSquareMeter =
            initialEnthalpy(shells, regionalEnthalpy, shellIndex) + shell.enthalpyChangeJoulesPerSquareMeter;
        trial.equilibrium = shell.equilibrium;
    }
    using BranchHistory = std::array<MixtureCoolingBranch, 2>;
    std::unique_ptr<BranchHistory[]> branchHistory;
    for (int attempt = 0; attempt < maximumIterations; ++attempt) {
        const auto surfaceTemperature =
            prepareTemperatureResponse(geometry, shells, iteration, surfaceResistanceSquareMeterKelvinsPerWatt,
                                       emissivity, stepSeconds, absorbedPowerWattsPerSquareMeter, includeConvection);
        if (!surfaceTemperature) {
            return std::nullopt;
        }
        const double outgoingFlux =
            material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, *surfaceTemperature, 0.0);
        const auto converged =
            confirmEnthalpyTransfers(enthalpyTable, geometry, shells, iteration, regionalEnthalpy,
                                     outgoingFlux - absorbedPowerWattsPerSquareMeter, stepSeconds, includeConvection);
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
        // Repeating the affine phase and convection branches can trap the linear solve.
        // Compare both previous branch sets exactly before requesting a shorter step.
        constexpr int firstHistoryAttempt = 2;
        if (attempt < firstHistoryAttempt) {
            continue;
        }
        if (attempt == firstHistoryAttempt) {
            branchHistory.reset(new (std::nothrow) BranchHistory[shells.size()]);
        }
        // The iteration budget still bounds a trial if the optional history is unavailable.
        if (!branchHistory) {
            continue;
        }

        const std::size_t recordSlot = static_cast<std::size_t>(attempt) % 2U;
        bool repeatsPrevious = attempt > firstHistoryAttempt;
        bool repeatsTwoBack = attempt > firstHistoryAttempt + 1;
        for (std::size_t index = 0; index < shells.size(); ++index) {
            const auto& equilibrium = iteration[index].equilibrium;
            const MixtureCoolingBranch branch{
                equilibrium.temperatureSlopeKelvinPerJoule, equilibrium.upperEnthalpyKnotIndex,
                includeConvection &&
                    hasOutwardConvection(geometry[index],
                                         shells[index].inwardConvectiveConductanceWattsPerSquareMeterKelvin, iteration,
                                         index)};
            auto& history = branchHistory[index];
            repeatsPrevious = repeatsPrevious && branch == history[1U - recordSlot];
            repeatsTwoBack = repeatsTwoBack && branch == history[recordSlot];
            history[recordSlot] = branch;
        }
        if (repeatsPrevious || repeatsTwoBack) {
            return std::nullopt;
        }
    }
    return std::nullopt;
}

} // namespace

std::optional<double> advanceMixtureRadialCooling(const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                                  std::span<MixtureCoolingShell> shells,
                                                  std::span<MixtureCoolingIteration> iteration,
                                                  double surfaceResistance, double emissivity, double stepSeconds,
                                                  double absorbedPower) noexcept {
    return advanceRadialCooling(enthalpyTable, shells, shells, iteration, {}, surfaceResistance, emissivity,
                                stepSeconds, absorbedPower, true);
}

std::optional<double> advanceMixtureRadialCooling(const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                                  std::span<const MixtureCoolingShell> geometry,
                                                  std::span<CompactMixtureCoolingShell> shells,
                                                  std::span<MixtureCoolingIteration> iteration,
                                                  std::span<const double> regionalEnthalpy, double surfaceResistance,
                                                  double emissivity, double stepSeconds,
                                                  double absorbedPower) noexcept {
    return advanceRadialCooling(enthalpyTable, geometry, shells, iteration, regionalEnthalpy, surfaceResistance,
                                emissivity, stepSeconds, absorbedPower, true);
}

std::optional<double> advanceMixtureRadialConduction(const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                                     std::span<MixtureCoolingShell> shells,
                                                     std::span<MixtureCoolingIteration> iteration,
                                                     double surfaceResistance, double emissivity,
                                                     double stepSeconds) noexcept {
    return advanceRadialCooling(enthalpyTable, shells, shells, iteration, {}, surfaceResistance, emissivity,
                                stepSeconds, 0.0, false);
}

std::optional<double> advanceMixtureRadialConduction(const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
                                                     std::span<const MixtureCoolingShell> geometry,
                                                     std::span<CompactMixtureCoolingShell> shells,
                                                     std::span<MixtureCoolingIteration> iteration,
                                                     std::span<const double> regionalEnthalpy, double surfaceResistance,
                                                     double emissivity, double stepSeconds,
                                                     double absorbedPower) noexcept {
    return advanceRadialCooling(enthalpyTable, geometry, shells, iteration, regionalEnthalpy, surfaceResistance,
                                emissivity, stepSeconds, absorbedPower, false);
}

} // namespace derivean::simulation::mixtureRadialCooling

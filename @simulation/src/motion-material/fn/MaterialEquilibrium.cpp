#include "motion-material/fn/MaterialEquilibrium.hpp"
#include "isentropic/fn/MaterialTrial.hpp"
#include <numeric>

namespace derivean::simulation::motion {
namespace {
using namespace thermodynamics;
using namespace thermodynamics::mixture;
using thermodynamics::isentropic::materialTrial;
using thermodynamics::isentropic::meltingTrial;

// Use the ordinary S04 enthalpy allocation only inside its closed two-state interval.
std::optional<PressureTrial> mixedTrial(const Composition& composition, Inventory inventory, double pressurePascals) {
    auto trial = meltingTrial(composition, pressurePascals);
    if (!trial || enthalpyResidual(trial->balance, inventory, pressurePascals) > 0) {
        return {};
    }
    const auto upper = sumContributions(composition, trial->equilibria, true);
    if (!upper || enthalpyResidual(*upper, inventory, pressurePascals) < 0) {
        return {};
    }
    auto result = solveCoexistence(composition, inventory, pressurePascals, std::move(*trial), *upper);
    if (!result || !result->ambiguousComponents.empty()) {
        return {};
    }
    return std::move(*result);
}

bool hotBranch(const PressureTrial& trial) {
    return std::ranges::all_of(trial.equilibria, [](const auto& equilibrium) {
        return !equilibrium.upper && equilibrium.lower.liquidMassFraction > 0;
    });
}

// Try a local two-variable Newton solve on the molten branches. Its initial
// iterate is fixed, independent of the last evaluation or state before a restore.
std::optional<ThermodynamicState> tryMolten(const Composition& composition, Inventory inventory) {
    double pressure = 80.e9;
    double temperature = 4250.;
    double previousPressure = pressure;
    double previousTemperature = temperature;
    bool melting = false;
    for (unsigned iteration = 0; iteration < 12; ++iteration) {
        auto trial =
            melting ? mixedTrial(composition, inventory, pressure) : materialTrial(composition, pressure, temperature);
        // A Newton proposal can cross the temperature limit at its new pressure.
        // Backtrack both coordinates towards the last supported state of this solve.
        if (!trial && !melting && iteration != 0) {
            pressure = std::midpoint(previousPressure, pressure);
            temperature = std::midpoint(previousTemperature, temperature);
            continue;
        }
        if (!trial) {
            return {};
        }
        previousPressure = pressure;
        previousTemperature = temperature;
        if (!melting && !hotBranch(*trial)) {
            melting = true;
            trial = mixedTrial(composition, inventory, pressure);
            if (!trial) {
                return {};
            }
        }
        if (withinResidualBudgets(*trial, inventory, pressure)) {
            trial->balance.volumeCubicMeters = inventory.volumeCubicMeters;
            trial->balance.internalEnergyJoules = inventory.internalEnergyJoules;
            auto state = reportState(composition, pressure, trial->temperatureKelvin, trial->equilibria, trial->balance,
                                     EvaluationPurpose::occupiedVolume);
            if (state) {
                return std::move(*state);
            }
            return {};
        }

        constexpr double pressureIncrement = 1.e5;
        auto compressed = melting ? mixedTrial(composition, inventory, pressure + pressureIncrement)
                                  : materialTrial(composition, pressure + pressureIncrement, temperature);
        if (!compressed) {
            return {};
        }
        const double volumeError = inventory.volumeCubicMeters - trial->balance.volumeCubicMeters;
        const double pressureVolumeChange = compressed->balance.volumeCubicMeters - trial->balance.volumeCubicMeters;
        if (!(pressureVolumeChange < 0)) {
            return {};
        }
        double nextPressure;
        if (melting) {
            nextPressure = pressure + pressureIncrement * (volumeError / pressureVolumeChange);
        } else {
            constexpr double temperatureIncrement = .01;
            auto hotter = materialTrial(composition, pressure, temperature + temperatureIncrement);
            if (!hotter || !hotBranch(*hotter) || !hotBranch(*compressed)) {
                return {};
            }
            const double energyError = inventory.internalEnergyJoules - trial->balance.internalEnergyJoules;
            const double thermalVolumeChange = hotter->balance.volumeCubicMeters - trial->balance.volumeCubicMeters;
            const double thermalEnergyChange =
                hotter->balance.internalEnergyJoules - trial->balance.internalEnergyJoules;
            const double pressureEnergyChange =
                compressed->balance.internalEnergyJoules - trial->balance.internalEnergyJoules;
            const double determinant =
                pressureVolumeChange * thermalEnergyChange - thermalVolumeChange * pressureEnergyChange;
            if (!(determinant < 0) || !std::isfinite(determinant)) {
                return {};
            }
            nextPressure =
                pressure + pressureIncrement *
                               ((volumeError * thermalEnergyChange - energyError * thermalVolumeChange) / determinant);
            temperature += temperatureIncrement *
                           ((energyError * pressureVolumeChange - volumeError * pressureEnergyChange) / determinant);
        }
        if (!std::isfinite(nextPressure) || !std::isfinite(temperature)) {
            return {};
        }
        pressure = nextPressure < composition.minimumPressurePascals
                       ? std::midpoint(pressure, composition.minimumPressurePascals)
                   : nextPressure > composition.maximumPressurePascals
                       ? std::midpoint(pressure, composition.maximumPressurePascals)
                       : nextPressure;
    }
    return {};
}
} // namespace

thermodynamics::mixture::Result<thermodynamics::ThermodynamicState> recoverEquilibrium(
    std::span<const world::ComponentMass> components, std::span<const thermodynamics::ComponentLaw> laws,
    const thermodynamics::mixture::Composition& composition, thermodynamics::mixture::Inventory inventory) {
    if (composition.constituents.size() == 2 && inventory.volumeCubicMeters > 0 &&
        std::isfinite(inventory.volumeCubicMeters * composition.maximumPressurePascals) &&
        std::isfinite(inventory.internalEnergyJoules)) {
        if (auto state = tryMolten(composition, inventory)) {
            return std::move(*state);
        }
    }
    return thermodynamics::recoverFromVolumeAndEnergy(components, laws, inventory.volumeCubicMeters,
                                                      inventory.internalEnergyJoules);
}
} // namespace derivean::simulation::motion

#include "planet-probe/fn/SilicateProfile.hpp"

#include "magma/fn/SilicateDensity.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "magma/fn/SilicateViscosity.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::planet {

std::optional<SilicateProfile> silicateProfile(const world::MaterialView& view, std::size_t ordinal,
                                               const interior::MantleShell& shell,
                                               double referencePotentialTemperatureKelvin) {
    const auto interval = magma::meltingInterval(shell.samplePressurePascals);
    if (!interval || ordinal >= view.portions.size() || !view.block || !view.inventory || !view.inventory->grid ||
        view.owner.block == world::centerBlock) {
        return {};
    }
    if (world::definitionAt(view, ordinal).identity != magma::retainedSilicateIdentity()) {
        return {};
    }
    const auto& portion = view.portions[ordinal];
    if (portion.composition >= view.inventory->compositions.size() ||
        !magma::silicateFractions(view.inventory->compositions[portion.composition])) {
        return {};
    }
    const auto& inventory = *view.inventory;
    const auto fractions = magma::silicateFractions(inventory.compositions.at(portion.composition));
    const auto support = world::portionSupportCubicMeters(inventory, {view.owner, ordinal});
    const auto state = magma::localState(portion.balance, support, magma::formationOffset(*fractions), shell);
    if (!state) {
        return {};
    }
    const auto local = magma::meltingInterval(state->pressurePascals);
    if (!local) {
        return {};
    }
    magma::SilicateReading phase{magma::potentialTemperature(*state, shell, referencePotentialTemperatureKelvin),
                                 state->temperatureKelvin, state->meltFraction};
    SilicateProfile result{phase, shell.samplePressurePascals, shell.referenceDensityKilogramsPerCubicMeter};
    result.pressurePascals = state->pressurePascals;
    result.soundSpeedMetersPerSecond = state->soundSpeedMetersPerSecond;
    result.storedDensityKilogramsPerCubicMeter = world::massKilograms(portion.balance) / support;
    result.dryVolume = magma::silicateVolume(state->pressurePascals, phase);
    if (result.dryVolume) {
        result.viscosity = magma::silicateViscosity(state->pressurePascals, phase, *local);
    }
    result.extrapolatedLiquidPressure =
        phase.meltFraction > 0. && pyrolite::extrapolatedThermalPressure(phase.temperatureKelvin);
    result.fixedCrystalAssemblage =
        phase.meltFraction < 1. && phase.temperatureKelvin > pyrolite::maximumSolidTableTemperatureKelvin;
    return result;
}

} // namespace derivean::simulation::planet

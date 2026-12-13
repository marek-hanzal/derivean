#include "planet-probe/fn/SilicateProfile.hpp"

#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateDensity.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "rheology/fn/SilicateResponse.hpp"
#include "silicate-equilibrium/fn/OxideBalance.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/constant/Resolution.hpp"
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
    const double mass = world::massKilograms(portion.balance);
    const auto phase = magma::readSilicate(mass, world::enthalpyJoules(portion.balance), shell,
                                           referencePotentialTemperatureKelvin, *interval);
    if (!phase) {
        return {};
    }
    SilicateProfile result{*phase, shell.samplePressurePascals, shell.referenceDensityKilogramsPerCubicMeter};
    const auto& inventory = *view.inventory;
    result.dryDensityKilogramsPerCubicMeter =
        magma::silicateDensityKilogramsPerCubicMeter(shell.samplePressurePascals, *phase);
    result.extrapolatedLiquidPressure =
        phase->meltFraction > 0. && pyrolite::extrapolatedThermalPressure(phase->temperatureKelvin);
    result.fixedCrystalAssemblage =
        phase->meltFraction < 1. && phase->temperatureKelvin > pyrolite::maximumSolidTableTemperatureKelvin;
    // A cut or moving part need not occupy the entire cell. Do not assign it the enclosing volume.
    if (view.state == world::MaterialState::Single && view.portions.size() == 1 &&
        !inventory.layouts.contains(view.owner) && !inventory.partIndex.contains(view.owner)) {
        const double volume = world::volumeCubicMeters(*inventory.grid, view.owner);
        if (volume > 0. && std::isfinite(volume)) {
            result.storedDensityKilogramsPerCubicMeter = mass / volume;
        }
    }

    // Only a completely molten portion in the dry phase model has a known liquid recipe.
    // A crystal mass fraction alone supplies neither crystal volume nor liquid composition.
    if (phase->meltFraction == 1.) {
        result.homogeneousLiquid =
            pyrolite::liquidAtPressureTemperature(shell.samplePressurePascals, phase->temperatureKelvin);
    }
    if (portion.composition >= inventory.compositions.size()) {
        return result;
    }
    if (const auto fractions = magma::silicateFractions(inventory.compositions[portion.composition])) {
        auto elements = *fractions;
        for (auto& quantity : elements) {
            quantity *= mass;
        }
        result.oxideComparison =
            silicate::oxideBalance(elements, shell.samplePressurePascals, phase->temperatureKelvin);
        if (phase->meltFraction == 1.) {
            result.response = rheology::evaluateSilicateResponse({.pressurePascals = shell.samplePressurePascals,
                                                                  .temperatureKelvin = phase->temperatureKelvin,
                                                                  .liquidElements = *fractions});
        }
    }
    return result;
}

} // namespace derivean::simulation::planet

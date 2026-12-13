#include "lava-transport/fn/SupplyLava.hpp"

#include "lava-cooling/fn/CoolLava.hpp"
#include "mantle-rheology/fn/MantleRheology.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

std::optional<double> supplyLava(const MagmaPath& path, const world::TerrainRift& rift, const MantleNetwork& network,
                                 double conductivityWattsPerMeterKelvin, LavaPulse& pulse) {
    // All extracted material went through the inlet. Only the surviving
    // liquid reaches daylight. Its share lowers discharge, not duration.
    const auto& amount = path.transfer.delivered;
    const auto phase = silicateMeltingInterval(0.);
    const double area = path.feederWidthMeters * (2. * rift.halfLengthMeters - rift.tipLengthMeters);
    const double rate = network.basalDensityKilogramsPerCubicMeter * path.velocityMetersPerSecond * area;
    if (!phase || !(rate > 0.) || amount.mass <= 0 || amount.internalEnergy <= 0) {
        return {};
    }
    const double specific = world::specificEnergyJoulesPerKilogram(amount.internalEnergy, amount.mass);
    const double duration = world::massKilograms({.mass = path.transfer.extracted.mass}) / rate;
    const double density = network.densityKilogramsPerCubicMeter;
    const double temperature = std::max(phase->solidusKelvin, (specific - silicateFusionEnergyJoulesPerKilogram) /
                                                                  silicateHeatCapacityJoulesPerKilogramKelvin);
    const auto viscosity = silicateViscosityPascalSeconds(temperature, 1., phase->solidusKelvin);
    const auto cooling =
        coolLava({specific, path.hostTemperatureKelvin, conductivityWattsPerMeterKelvin, density}, duration);
    if (!cooling || !viscosity) {
        return {};
    }

    // Incoming separated liquid carries the entire latent term. When
    // freezing is complete the mass still owns c*T_s. The wall receives
    // the conducted part of the excess, already in the same upper stock.
    const double onset = silicateHeatCapacityJoulesPerKilogramKelvin * phase->solidusKelvin;
    const double loss = cooling->emittedJoulesPerSquareMeter + cooling->conductedJoulesPerSquareMeter;
    if (!(specific > onset && loss > 0. && std::isfinite(loss))) {
        return {};
    }
    const double kilograms = world::massKilograms({.mass = amount.mass});
    world::QuantityCount remaining{};
    if (!world::quantizeHeat(kilograms * onset, remaining) || remaining <= 0 || remaining > amount.internalEnergy) {
        return {};
    }
    const auto removed = amount.internalEnergy - remaining;
    const double emitted =
        world::internalEnergyJoules({.internalEnergy = removed}) * (cooling->emittedJoulesPerSquareMeter / loss);
    world::QuantityCount radiation{};
    if (!world::quantizeHeat(emitted, radiation) || radiation < 0) {
        return {};
    }
    radiation = std::min(removed, radiation);
    pulse = {.markerIndex = path.markerIndex,
             .cellIndex = path.cellIndex,
             .delivered = amount,
             .durationSeconds = duration,
             .liquidTemperatureKelvin = temperature,
             .groundTemperatureKelvin = path.hostTemperatureKelvin,
             .densityKilogramsPerCubicMeter = density,
             .outletHeightMeters = path.outletHeightMeters,
             .gravityMetersPerSecondSquared = network.gravityMetersPerSecondSquared,
             .viscosityPascalSeconds = *viscosity,
             .cooling = *cooling,
             .emittedEnergy = radiation,
             .conductedEnergy = removed - radiation};
    return loss / (density * (specific - onset));
}

} // namespace derivean::simulation::planet

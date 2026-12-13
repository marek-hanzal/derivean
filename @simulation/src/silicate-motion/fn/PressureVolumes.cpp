#include "silicate-motion/fn/PressureVolumes.hpp"
#include "parallel/fn/ParallelRanges.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "silicate-energy/fn/SilicateResponse.hpp"
#include "silicate-motion/schema/PressureShare.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {
namespace {

// Pressure-equilibrium closure (see Shashkov in credits). Eliminate each
// temperature from the energy equation, leaving one scalar volume residual.
// Every portion keeps its own internal energy and chemical datum.
bool closeVolume(std::span<PressureShare> shares, double available, double pressure) {
    for (unsigned iteration = 0; iteration < 32; ++iteration) {
        const auto melting = magma::meltingInterval(pressure);
        if (!melting) {
            return false;
        }
        double volume = 0., derivative = 0., correction = 0.;
        bool resolved = true;
        for (auto& share : shares) {
            const double fraction = std::clamp((share.temperature - melting->solidusKelvin) /
                                                   (melting->liquidusKelvin - melting->solidusKelvin),
                                               0., 1.);
            const auto response = magma::silicateResponse(pressure, share.temperature, fraction, share.density);
            if (!response || !(response->energyTemperature > 0. && magma::responseDeterminant(*response) > 0.)) {
                return false;
            }
            const double residual = response->energy - share.energy;
            resolved &=
                std::abs(residual) <= magma::silicateInversionTolerance *
                                          std::max(std::abs(share.energy), magma::liquidusEnthalpyJoulesPerKilogram);
            share.density = 1. / response->volume;
            share.energyStep = residual / response->energyTemperature;
            share.pressureSlope = response->energyPressure / response->energyTemperature;
            volume += share.mass * response->volume;
            correction += share.mass * response->volumeTemperature * share.energyStep;
            derivative += share.mass * (response->volumePressure - response->volumeTemperature * share.pressureSlope);
        }
        if (resolved && std::abs(volume - available) <= magma::silicateInversionTolerance * available) {
            for (const auto& share : shares.subspan(1)) {
                share.portion->transportedVolumeCubicMeters = share.mass / share.density;
            }
            return true;
        }
        const double next = std::clamp(pressure + (available - volume + correction) / derivative, 0., 140.e9);
        for (auto& share : shares) {
            share.temperature =
                std::clamp(share.temperature - share.energyStep - share.pressureSlope * (next - pressure), 300.,
                           pyrolite::maximumLiquidTemperatureKelvin);
        }
        pressure = next;
    }
    return false;
}
} // namespace

bool pressureVolumes(world::MaterialInventory& inventory, const magma::MagmaOcean& ocean) {
    std::vector<double> offsets;
    for (const auto& recipe : inventory.compositions) {
        const auto fractions = magma::silicateFractions(recipe);
        if (!fractions) {
            return false;
        }
        offsets.push_back(magma::formationOffset(*fractions));
    }
    const auto& grid = *inventory.grid;
    std::vector<world::MaterialBlock*> planes;
    for (const auto& layer : ocean.layers) {
        for (std::uint32_t panel = 0; panel < world::centerBlock; ++panel) {
            planes.push_back(&world::writableBlock(inventory, {panel, {0, 0, layer.radialIndex}}));
        }
    }
    // The directory is frozen before workers take disjoint writable planes.
    return parallelRanges(planes.size(), 1u, [&](std::uint32_t first, std::uint32_t last) {
        std::vector<PressureShare> shares;
        for (auto index = first; index < last; ++index) {
            const auto panel = index % world::centerBlock;
            const auto& layer = ocean.layers[index / world::centerBlock];
            auto& block = *planes[index];
            for (std::uint32_t local = 0; local < block.ranges.size(); ++local) {
                const auto& range = block.ranges[local];
                if (range.count == 1) {
                    continue;
                }
                const auto column = local + panel * grid.panelWidth * grid.panelWidth;
                const auto root = world::columnAddress(grid, layer.radialIndex, column);
                const auto& cell = layer.cells[column];
                shares.clear();
                for (auto& portion : std::span(block.portions).subspan(range.first, range.count)) {
                    if (!shares.empty() && !world::isAdvected(portion)) {
                        continue;
                    }
                    const auto mass = world::massKilograms(portion.balance);
                    const auto energy =
                        world::internalEnergyJoules(portion.balance) / mass - offsets.at(portion.composition);
                    shares.push_back(
                        {&portion, mass, energy, cell.temperatureKelvin, cell.bulkDensityKilogramsPerCubicMeter});
                }
                const auto layout = inventory.layouts.find(root);
                const double volume = layout == inventory.layouts.end() ? world::volumeCubicMeters(grid, root)
                                                                        : layout->second.supportCubicMeters.at(0);
                if (shares.size() > 1 &&
                    !closeVolume(shares, volume + world::surfaceVolumeChangeCubicMeters(inventory, root),
                                 cell.pressurePascals)) {
                    return false;
                }
            }
        }
        return true;
    });
}
} // namespace derivean::simulation::motion

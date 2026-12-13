#include "shell-support/fn/ShellThickness.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <stdexcept>

namespace derivean::simulation::planet {
namespace {

bool validProfile(const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
                  double durationSeconds) {
    if (!inventory.grid || !inventory.partition.empty() || !inventory.layouts.empty() || !inventory.partIndex.empty() ||
        !inventory.movingParts.empty() || !(durationSeconds >= 0. && std::isfinite(durationSeconds))) {
        return false;
    }
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto& shells = profile.shells;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth) || !grid.transitionIntervals ||
        radii.size() < 3 || radii.size() != shells.size() || radii[radii.size() - 2] != grid.planetRadiusMeters ||
        (!inventory.surfaceDisplacementsMeters.empty() &&
         inventory.surfaceDisplacementsMeters.size() != grid.totalCellCount)) {
        return false;
    }
    for (std::size_t index = 0; index < shells.size(); ++index) {
        const auto& shell = shells[index];
        const bool exterior = index + 1 == shells.size();
        if (shell.outerRadiusMeters != radii[index] || !std::isfinite(radii[index]) ||
            !(radii[index] > (index ? radii[index - 1] : 0.)) ||
            !(shell.outerPressurePascals >= 0. && shell.outerPressurePascals <= 140.e9) ||
            !std::isfinite(shell.outerEnclosedMassKilograms) ||
            !std::isfinite(shell.referenceDensityKilogramsPerCubicMeter) ||
            (exterior ? shell.referenceDensityKilogramsPerCubicMeter != 0. || shell.outerPressurePascals != 0.
                      : !(shell.referenceDensityKilogramsPerCubicMeter > 0.))) {
            return false;
        }
        const double innerMass = index ? shells[index - 1].outerEnclosedMassKilograms : 0.;
        if (exterior ? shell.outerEnclosedMassKilograms != innerMass : shell.outerEnclosedMassKilograms <= innerMass) {
            return false;
        }
    }
    // A continuous pressure field is required even beneath a disconnected layer.
    for (const auto& shell : shells) {
        const auto sample = sampleHydrostaticProfile(profile, shell.outerRadiusMeters);
        if (!sample || sample->pressurePascals != shell.outerPressurePascals) {
            return false;
        }
    }
    return true;
}

std::optional<SilicateStrength> strengthAtRadius(const HydrostaticProfile& profile, double radiusMeters,
                                                 double energyJoulesPerKilogram, double durationSeconds) {
    const auto sample = sampleHydrostaticProfile(profile, radiusMeters);
    if (!sample) {
        return {};
    }
    const auto thermal = silicateThermalState(energyJoulesPerKilogram, sample->pressurePascals);
    return thermal ? silicateStrength(*thermal, sample->pressurePascals, durationSeconds) : std::nullopt;
}

bool integrateLayer(const HydrostaticProfile& profile, double bottomMeters, double topMeters,
                    const SilicateStrength& top, double energyJoulesPerKilogram, double durationSeconds,
                    double& connectedFraction, double& thicknessMeters) {
    // At fixed stock energy both melting limits rise with pressure. The connected
    // area x = G/G_intact and viscosity therefore cannot decrease with depth.
    // In partial melt, Bower (14–15) with our end members gives
    // d log(eta)/d log(x) = 11.5 ln(10) (8x/3) sech²(8x/3).
    // This is unimodal and > 1 at both 1/64 and 1. Hence G/eta cannot rise
    // from x >= 1/64 onward, nor in solid rock. The running minimum is then
    // constant to the next stock boundary, even as the local response changes.
    constexpr double monotoneModulusPascals = intactShearModulusPascals / 64.;
    connectedFraction = std::min(connectedFraction, top.retainedShearModulusPascals / intactShearModulusPascals);
    // Below the cutoff, t G/eta <= 1 also guarantees increasing retained
    // modulus, since x exp(-a x) rises up to a x = 1 for fixed viscosity.
    if (top.shearModulusPascals < monotoneModulusPascals &&
        (monotoneModulusPascals / top.dynamicViscosityPascalSeconds) * durationSeconds > 1.) {
        // Close to disconnection the Maxwell factor can fall faster than x rises.
        // Resolve just this interval. At half-metre spacing a monotone prefix
        // varying by <= 1/64 has a trapezoid bracket half-width below 4 mm.
        // Below 1e-14 even the full mantle can add less than 30 nm.
        constexpr double spacingMeters = 0.5;
        while (topMeters > bottomMeters && connectedFraction > 1.e-14) {
            const double nextMeters = std::max(bottomMeters, topMeters - spacingMeters);
            const auto next = strengthAtRadius(profile, nextMeters, energyJoulesPerKilogram, durationSeconds);
            if (!next || nextMeters == topMeters) {
                return false;
            }
            const double previous = connectedFraction;
            connectedFraction = std::min(previous, next->retainedShearModulusPascals / intactShearModulusPascals);
            thicknessMeters += (topMeters - nextMeters) * 0.5 * (previous + connectedFraction);
            topMeters = nextMeters;
            if (next->shearModulusPascals >= monotoneModulusPascals) {
                break;
            }
        }
    }
    thicknessMeters += (topMeters - bottomMeters) * connectedFraction;
    return true;
}

const world::MaterialPortion* dryStock(const world::MaterialInventory& inventory, const world::MaterialBlock& block,
                                       const world::MaterialRange& range) {
    if (range.state != world::MaterialState::Single || range.count != 1 || range.first >= block.portions.size()) {
        return nullptr;
    }
    const auto& portion = block.portions[range.first];
    if (portion.balance.mass <= 0 || portion.balance.internalEnergy < 0 || world::isAdvected(portion)) {
        return nullptr;
    }
    try {
        const auto& identity = world::definitionAt(inventory, block, range.first).identity;
        return isDrySilicate(inventory, identity, portion) ? &portion : nullptr;
    } catch (const std::out_of_range&) {
        // A missing local code, palette entry or definition leaves no identified stock.
        return nullptr;
    }
}

bool integrateColumns(const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
                      double durationSeconds, std::uint32_t firstCell, std::span<double> connected,
                      std::span<double> thicknesses) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    const auto surface = radii.size() - 2;
    for (auto layer = surface; layer > 0; --layer) {
        const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(layer - 1);
        const double pressure = profile.shells[layer].outerPressurePascals;
        const auto interval = silicateMeltingInterval(pressure);
        if (!interval) {
            return false;
        }
        // Pin one plane until all its requested columns have been read. Even a
        // one-plane archive cache needs only one read per silicate plane.
        for (std::size_t start = 0; start < thicknesses.size(); start += planeSize) {
            const auto address = world::columnAddress(grid, plane, firstCell + start);
            const auto block = world::readBlock(inventory, address.block, plane);
            if (!block || block->ranges.size() != planeSize) {
                return false;
            }
            const auto end = std::min(start + planeSize, thicknesses.size());
            for (auto index = start; index < end; ++index) {
                const auto cell = firstCell + index;
                const auto* portion = dryStock(inventory, *block, block->ranges[cell % planeSize]);
                if (!portion) {
                    return false;
                }
                if (connected[index] == 0.) {
                    continue;
                }
                const double shift = layer == surface ? world::surfaceDisplacementMeters(inventory, cell) : 0.;
                const double outer = radii[layer] + shift;
                const double inner = radii[layer - 1];
                if (!(2. * std::abs(shift) <= radii[layer] - inner && outer < radii.back())) {
                    return false;
                }
                const auto energy = world::specificInternalEnergyJoulesPerKilogram({.portions = {portion, 1}});
                if (!energy) {
                    return false;
                }
                // The spherical reference has zero pressure above the datum.
                // A depression starts inside it, at the actual displaced radius.
                std::optional<SilicateStrength> top;
                if (shift < 0.) {
                    top = strengthAtRadius(profile, outer, *energy, durationSeconds);
                } else if (const auto thermal = silicateThermalState(*energy, *interval)) {
                    top = silicateStrength(*thermal, pressure, durationSeconds);
                }
                if (!top || !integrateLayer(profile, inner, outer, *top, *energy, durationSeconds, connected[index],
                                            thicknesses[index])) {
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace

std::optional<double> shellThicknessMeters(const world::MaterialInventory& inventory, const HydrostaticProfile& profile,
                                           std::uint32_t cellIndex, double durationSeconds) {
    if (!validProfile(inventory, profile, durationSeconds) || cellIndex >= inventory.grid->totalCellCount) {
        return {};
    }
    double connected = 1.;
    double thickness{};
    if (!integrateColumns(inventory, profile, durationSeconds, cellIndex, {&connected, 1}, {&thickness, 1})) {
        return {};
    }
    return thickness;
}

std::optional<std::vector<double>> shellThicknessesMeters(const world::MaterialInventory& inventory,
                                                          const HydrostaticProfile& profile, double durationSeconds) {
    if (!validProfile(inventory, profile, durationSeconds)) {
        return {};
    }
    std::vector<double> connected(inventory.grid->totalCellCount, 1.);
    std::vector<double> thicknesses(connected.size());
    if (!integrateColumns(inventory, profile, durationSeconds, 0, connected, thicknesses)) {
        return {};
    }
    return thicknesses;
}

} // namespace derivean::simulation::planet

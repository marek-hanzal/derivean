#include "shell-support/fn/ShellThickness.hpp"

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "shell-support/fn/SupportSection.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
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
         inventory.surfaceDisplacementsMeters.size() != grid.totalCellCount) ||
        (!inventory.basalDisplacementsMeters.empty() &&
         (radii.size() < 4 || inventory.basalDisplacementsMeters.size() != grid.totalCellCount))) {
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
    SupportQuadrature quadrature{surface};
    const auto& basal = inventory.basalDisplacementsMeters;
    for (auto layer = surface; layer > 0; --layer) {
        const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(layer - 1);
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
                double outer = radii[layer];
                double inner = radii[layer - 1];
                if (layer == surface) {
                    const double shift = world::surfaceDisplacementMeters(inventory, cell);
                    if (!(2. * std::abs(shift) <= outer - inner)) {
                        return false;
                    }
                    outer += shift;
                    if (!basal.empty()) {
                        inner += basal[cell];
                    }
                } else if (layer + 1 == surface && !basal.empty()) {
                    outer += basal[cell];
                }
                // Validate both sides even when molten material cuts the stress path.
                if (!(inner > 0. && outer > inner && outer < radii.back())) {
                    return false;
                }
                if (connected[index] == 0.) {
                    continue;
                }
                const auto energy = world::specificInternalEnergyJoulesPerKilogram({.portions = {portion, 1}});
                if (!energy || !integrateSupport(profile, outer, inner, *energy, durationSeconds, quadrature,
                                                 connected[index], thicknesses[index])) {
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

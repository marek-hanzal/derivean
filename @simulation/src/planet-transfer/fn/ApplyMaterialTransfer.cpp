#include "planet-transfer/fn/ApplyMaterialTransfer.hpp"
#include "planet/fn/ChemicalBalance.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "magma/fn/RefreshMagmaOcean.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <numeric>
#include <ranges>

namespace derivean::simulation::planet {
namespace {

// Shell theorem (Bovy, credits.md). Integrate G M(r) / r² in the confirmed
// reference profile. Factoring out the distance keeps a centimetre lift
// measurable without subtracting two planet-scale potentials.
std::optional<double> potentialChange(const PlanetMaterials& materials, world::Vector3Double start,
                                      world::Vector3Double finish) {
    const double from = world::computeVectorLength(start), to = world::computeVectorLength(finish);
    const auto [lower, upper] = std::minmax(from, to);
    const auto& layers = materials.magmaOcean.layers;
    if (layers.empty() ||
        !(lower >= layers.back().shell.innerRadiusMeters && upper <= layers.front().shell.outerRadiusMeters)) {
        return {};
    }
    const auto& elements = materials.liquidCore.elements;
    double enclosed = std::accumulate(elements.begin(), elements.end(), 0.);
    double integral = 0.;
    for (const auto& layer : layers | std::views::reverse) {
        const auto& shell = layer.shell;
        const double inner = shell.innerRadiusMeters;
        const double first = std::max(lower, inner), last = std::min(upper, shell.outerRadiusMeters);
        const double density = shell.referenceDensityKilogramsPerCubicMeter;
        if (last > first) {
            const double coefficient = (4. * std::numbers::pi / 3.) * density;
            integral += (last - first) * ((enclosed - coefficient * inner * inner * inner) / (first * last) +
                                          coefficient * (last + first) / 2.);
        }
        if (last == upper) {
            break;
        }
        enclosed += density * shell.volumeCubicMeters;
    }
    return std::copysign(integral * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared,
                         to - from);
}
} // namespace

std::shared_ptr<const PlanetMaterials> applyMaterialTransfer(const PlanetMaterials& materials,
                                                             const MaterialTransfer& transfer,
                                                             time::SimulationClock target,
                                                             const StepProgress* progress) {
    if (!materials.inventory || !materials.inventory->grid) {
        return {};
    }
    const auto& inventory = *materials.inventory;
    const auto& grid = *inventory.grid;
    const auto cube = [&](const TransferSite& site) -> std::optional<world::MetricCube> {
        if (site.cellIndex >= grid.totalCellCount || site.voxel.edgeMeters != world::voxelEdgeMeters ||
            !std::isfinite(site.depthMeters) || site.depthMeters > grid.planetRadiusMeters) {
            return {};
        }
        return world::probeCube(grid, grid.cellDirections[site.cellIndex], site.depthMeters, site.voxel);
    };
    const auto first = cube(transfer.first), second = cube(transfer.second);
    if (!first || !second) {
        return {};
    }
    world::TransferInterval interval{target.epochSeconds, target.localSeconds, {{*first, *second}, {*second, *first}}};
    interval.partition = inventory.partition;
    const auto receiver =
        world::sampleVolume(grid, {}, grid.cellDirections[transfer.second.cellIndex], transfer.second.depthMeters);
    if (!receiver || (!interval.partition->contains(receiver->address) &&
                      !world::splitVolume(grid, *interval.partition, receiver->address, world::Division::Horizontal))) {
        return {};
    }
    auto candidate = world::prepareTransfers(
        inventory, std::span(&interval, 1),
        [&](auto from, auto to) {
            return potentialChange(materials, from, to);
        },
        [&] {
            return progress && progress->cancelled.load(std::memory_order_relaxed);
        });
    if (!candidate) {
        return {};
    }
    auto updated = std::make_shared<PlanetMaterials>(materials);
    updated->inventory = std::make_shared<const world::MaterialInventory>(std::move(*candidate));
    if (!magma::refreshMagmaOcean(updated->magmaOcean, *updated->inventory) || !chemicalBalanceAfterRefresh(*updated)) {
        return {};
    }
    return updated;
}
} // namespace derivean::simulation::planet

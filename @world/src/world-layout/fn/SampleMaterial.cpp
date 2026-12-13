#include "world-layout/fn/SampleMaterial.hpp"
#include "world-layout/fn/MaterialWindow.hpp"

#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/Connections.hpp"
#include "world-layout/fn/Connectivity.hpp"
#include "world-layout/fn/OccupiedSpace.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-strata/fn/StratumPieces.hpp"
#include "world-terrain-material/fn/TerrainMaterial.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>

namespace derivean::world {
namespace {

bool accumulate(MaterialSample& sample, const MaterialView& view, MaterialRegion region, double volume,
                std::size_t& shareIndex) {
    const auto found = std::ranges::find(sample.shares, region, &MaterialShare::region);
    shareIndex = static_cast<std::size_t>(found - sample.shares.begin());
    if (found == sample.shares.end()) {
        sample.shares.push_back({std::move(region)});
    }
    auto& share = sample.shares[shareIndex];
    share.volumeCubicMeters += volume;
    const auto& inventory = *view.inventory;
    for (const auto& owner : share.region.owners) {
        const auto* part = std::get_if<PartIdentity>(&owner.owner);
        const double support = portionSupportCubicMeters(inventory, owner);
        if (!(support > 0.)) {
            return false;
        }
        const auto& balance = part ? portionAt(inventory, owner).balance : view.portions[owner.ordinal].balance;
        const double mass = massKilograms(balance);
        const double energy = internalEnergyJoules(balance);
        const double specific = specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass);
        share.massKilograms += mass * (volume / support);
        share.internalEnergyJoules += energy * (volume / support);
        sample.minimumSpecificInternalEnergy =
            std::min(sample.minimumSpecificInternalEnergy.value_or(specific), specific);
        sample.maximumSpecificInternalEnergy =
            std::max(sample.maximumSpecificInternalEnergy.value_or(specific), specific);
    }
    return true;
}

MaterialRegion pieceRegion(const MaterialView& view, const SpatialPiece& piece) {
    if (piece.moving) {
        const auto& layout = view.inventory->movingParts.at(piece.moving->part).layout;
        const auto* fill = piece.replacement ? piece.replacement : &layout.patches.at(piece.moving->patch).fill;
        return regionOf(view, fill, piece.moving->part);
    }
    if (piece.replacement) {
        return regionOf(view, piece.replacement);
    }
    return piece.stratumOrdinal ? stratumRegion(view, *piece.stratumOrdinal) : regionOf(view, piece.fill);
}

bool addRoot(MaterialSample& sample, const MaterialInventory& inventory, const MetricCube& cube, const VoxelPart& root,
             std::vector<SpatialPiece>& pieces) {
    const auto view = materialAt(inventory, root.address);
    auto local = piecesIn(inventory, root.address, cube);
    if (!includeStrata(local, view, cube) || !includeInserts(local, inventory, view, cube) ||
        !includeParts(local, inventory, view, cube)) {
        return false;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    double sum = 0.;
    for (auto& piece : local) {
        double amount = root.volumeCubicMeters;
        if (piece.completeCubicMeters > 0.) {
            amount = piece.completeCubicMeters;
        } else if (local.size() > 1) {
            auto window = materialWindow(inventory, cube, root.address);
            clipPiece(window, inventory, cube, piece);
            amount = intersection::windowVolume(window, cube);
        }
        if (!std::isfinite(amount) || amount < -roundoff) {
            return false;
        }
        // A small positive fragment can own the entire local internal energy extreme.
        // The size of an enclosing query must never erase its material.
        if (amount <= 0.) {
            continue;
        }
        if (!accumulate(sample, view, pieceRegion(view, piece), amount, piece.share) ||
            !appendConnected(pieces, inventory, cube, piece)) {
            return false;
        }
        sum += amount;
    }
    return std::abs(sum - root.volumeCubicMeters) <= volume * 1.e-9;
}

bool sampleTerrain(MaterialSample& sample, const MaterialInventory& inventory, const MetricCube& cube,
                   std::vector<TerrainFragment>& fragments) {
    // Read each owning plane once per column, including with a one-plane archive cache.
    std::ranges::stable_sort(fragments, {}, [](const TerrainFragment& fragment) -> const VolumeAddress& {
        return fragment.geometry.owner;
    });
    for (auto first = fragments.begin(); first != fragments.end();) {
        const auto& owner = first->geometry.owner;
        const auto view = materialAt(inventory, owner);
        // The reconstruction redistributes only the uniform upper stock and
        // its empty exterior. Never erase a parcel or infer a missing stock.
        if (inventory.layouts.contains(owner) || inventory.partIndex.contains(owner) ||
            std::ranges::any_of(view.portions, isAdvected) ||
            (surfaceSide(*inventory.grid, owner) < 0 && !view.portions.empty())) {
            return false;
        }
        auto last = first;
        double volume = 0.;
        while (last != fragments.end() && last->geometry.owner == owner) {
            volume += last->volumeCubicMeters;
            ++last;
        }
        std::size_t share{};
        if (!accumulate(sample, view, regionOf(view, nullptr), volume, share)) {
            return false;
        }
        for (; first != last; ++first) {
            first->share = share;
        }
    }
    return connectTerrainPieces(sample, cube, fragments);
}

bool sampleRoots(MaterialSample& sample, const MaterialInventory& inventory, const MetricCube& cube,
                 std::span<const VoxelPart> roots) {
    std::vector<SpatialPiece> pieces;
    std::optional<std::vector<VoxelPart>> displaced;
    if (!inventory.surfaceDisplacementsMeters.empty() || !inventory.basalDisplacementsMeters.empty()) {
        displaced = materialParts(inventory, cube, roots);
        if (!displaced) {
            return false;
        }
        roots = *displaced;
    }
    for (const auto& root : roots) {
        if (!addRoot(sample, inventory, cube, root, pieces)) {
            return false;
        }
    }
    return connectPieces(sample, inventory, cube, pieces);
}

} // namespace

std::optional<MaterialSample> sampleMaterial(const MaterialInventory& inventory, const VolumePartition& partition,
                                             const MetricCube& cube) {
    if (!inventory.grid) {
        return {};
    }
    // Compute ownership and contacts on the stored partition. Solver cuts change only
    // the requested leaf geometry and cannot create extra interfaces or round stocks.
    auto geometry = intersectCube(*inventory.grid, {}, cube);
    if (!geometry) {
        return {};
    }
    MaterialSample sample;
    std::vector<TerrainFragment> fragments;
    if (inventory.terrain && !measureTerrain(inventory, cube, *geometry, fragments)) {
        return {};
    }
    const bool sampled = fragments.empty() ? sampleRoots(sample, inventory, cube, geometry->parts)
                                           : sampleTerrain(sample, inventory, cube, fragments);
    if (!sampled) {
        return {};
    }
    if (!partition.empty()) {
        geometry = intersectCube(*inventory.grid, partition, cube);
        if (!geometry) {
            return {};
        }
    }
    sample.geometry = std::move(*geometry);
    return sample;
}

bool hasPassage(const MaterialSample& sample, std::size_t share, unsigned fromSide, unsigned toSide) {
    if (fromSide >= 6 || toSide >= 6 || fromSide == toSide) {
        return false;
    }
    return std::ranges::any_of(sample.components, [&](const MaterialComponent& component) {
        return component.share == share && component.boundarySquareMeters[fromSide] > 0. &&
               component.boundarySquareMeters[toSide] > 0.;
    });
}
} // namespace derivean::world

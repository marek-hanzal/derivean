#include "world-lava/fn/LavaChannel.hpp"

#include "world-lava-channel/fn/ChannelIntersection.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/RiftSection.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::world {
namespace {

double lengthMeters(const TerrainRift& rift) noexcept {
    return 2. * std::max(0., rift.halfLengthMeters - rift.tipLengthMeters);
}

bool emptyChannel(const TerrainRift& rift) noexcept {
    const auto& lava = rift.lava;
    return lava.fillMeters == 0. && lava.gapMeters == 0. && lava.roofMeters == 0.;
}

bool supportedChannel(const TerrainRift& rift) noexcept {
    const auto& [fill, gap, roof] = rift.lava;
    const double capacity = lavaChannelCapacityMeters(rift);
    return fill >= 0. && gap >= 0. && roof >= 0. && std::isfinite(capacity) && fill + gap + roof <= capacity &&
           ((roof == 0. && gap == 0.) || (roof > 0. && fill >= rift.overlapMeters));
}

bool distributeChannel(const TerrainRift& rift, const WorldGrid& grid, std::span<const std::uint32_t> cells,
                       std::span<double> additions) {
    if (cells.empty() || !supportedChannel(rift)) {
        return false;
    }
    const double total = lavaChannelVolumeCubicMeters(rift, rift.lava.fillMeters) +
                         lavaChannelAreaSquareMeters(rift) * rift.lava.roofMeters;
    if (!(total > 0. && std::isfinite(total))) {
        return false;
    }
    if (cells.size() == 1) {
        additions[cells.front()] += total;
        return true;
    }

    // Keep the largest intersection for the remainder. A grazing neighbour
    // must keep its own small positive integral, even below one ulp of total.
    double largest = 0.;
    std::uint32_t owner = cells.front();
    double distributed = 0.;
    for (const auto cell : cells) {
        const double volume =
            channelIntersectionCubicMeters(rift, grid.planetRadiusMeters, grid.cellPolygonCornerDirections[cell]);
        if (volume > largest) {
            additions[owner] += largest;
            distributed += largest;
            largest = volume;
            owner = cell;
        } else {
            additions[cell] += volume;
            distributed += volume;
        }
    }
    const double remaining = total - distributed;
    // Allow roundoff of the clipped spherical edges and quadrature, never
    // repair a missing piece of the profile by assigning it to the centre.
    if (!(remaining > 0. && std::abs(remaining - largest) <= 1.e-10 * total)) {
        return false;
    }
    additions[owner] += remaining;
    return true;
}

} // namespace

double lavaChannelAreaSquareMeters(const TerrainRift& rift) noexcept {
    return 2. * rift.halfMouthMeters * lengthMeters(rift);
}

double lavaChannelCapacityMeters(const TerrainRift& rift) noexcept {
    if (rift.halfMouthMeters <= 0. || lengthMeters(rift) == 0.) {
        return 0.;
    }
    return rift.overlapMeters + riftOpeningSquareMeters(rift) / rift.flankWidthMeters;
}

double lavaChannelVolumeCubicMeters(const TerrainRift& rift, double fillMeters) noexcept {
    const double depth = std::min(fillMeters, lavaChannelCapacityMeters(rift));
    if (!(depth > 0.)) {
        return 0.;
    }
    // Both side strips together narrow from twice their width to zero
    // at the overlap height. Beyond it only the open mouth can still fill.
    const double height = std::min(depth, rift.overlapMeters);
    const double sides =
        height > 0. ? (rift.halfBaseMeters - rift.halfMouthMeters) * height * (2. - height / rift.overlapMeters) : 0.;
    return lengthMeters(rift) * (2. * rift.halfMouthMeters * depth + sides);
}

double lavaChannelFillMeters(const TerrainRift& rift, double volumeCubicMeters) noexcept {
    const double capacity = lavaChannelCapacityMeters(rift);
    if (!(volumeCubicMeters > 0.) || capacity == 0.) {
        return 0.;
    }
    if (volumeCubicMeters >= lavaChannelVolumeCubicMeters(rift, capacity)) {
        return capacity;
    }
    const double shoulder = lavaChannelVolumeCubicMeters(rift, rift.overlapMeters);
    if (volumeCubicMeters >= shoulder) {
        return std::min(capacity,
                        rift.overlapMeters + (volumeCubicMeters - shoulder) / lavaChannelAreaSquareMeters(rift));
    }
    // Rationalize the small root (Goldberg, Eqs. 4–5 in docs/credits.md).
    // Form the squared remaining half-width from the unfilled section,
    // preserving the mouth even when much narrower than the base.
    const double length = lengthMeters(rift);
    const double missing = (shoulder - volumeCubicMeters) / length;
    const double squared = rift.halfMouthMeters * rift.halfMouthMeters +
                           (rift.halfBaseMeters - rift.halfMouthMeters) * (missing / rift.overlapMeters);
    return std::min(rift.overlapMeters, (volumeCubicMeters / length) / (rift.halfBaseMeters + std::sqrt(squared)));
}

bool addLavaChannelVolumes(const Terrain& terrain, const WorldGrid& grid, std::span<double> volumesCubicMeters) {
    const auto count = grid.totalCellCount;
    if (volumesCubicMeters.size() != count) {
        return false;
    }
    if (std::ranges::all_of(terrain.rifts, emptyChannel)) {
        return true;
    }
    if (grid.cellPolygonCornerDirections.size() != count || terrain.offsets.size() != count + 1 ||
        terrain.offsets.front() != 0 || terrain.offsets.back() != terrain.indices.size() ||
        !std::ranges::is_sorted(terrain.offsets)) {
        return false;
    }

    // Invert the conservative index after contact separation. Most channels
    // have only one candidate cell and need no angular integration.
    std::vector<std::uint32_t> offsets(terrain.rifts.size() + 1);
    for (const auto index : terrain.indices) {
        if (index >= terrain.rifts.size()) {
            return false;
        }
        ++offsets[index];
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    std::vector<std::uint32_t> cells(terrain.indices.size());
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        for (const auto index : terrainRiftIndices(terrain, cell)) {
            cells[--offsets[index]] = cell;
        }
    }
    std::vector<double> additions(count);
    for (std::size_t index = 0; index < terrain.rifts.size(); ++index) {
        const auto& rift = terrain.rifts[index];
        const auto owners = std::span{cells}.subspan(offsets[index], offsets[index + 1] - offsets[index]);
        if (!emptyChannel(rift) && !distributeChannel(rift, grid, owners, additions)) {
            return false;
        }
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        if (additions[cell] > 0.) {
            volumesCubicMeters[cell] += additions[cell];
        }
    }
    return true;
}

} // namespace derivean::world

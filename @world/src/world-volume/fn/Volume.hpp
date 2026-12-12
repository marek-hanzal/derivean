#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-volume/schema/VolumePartition.hpp"
#include "world-volume/schema/VolumeSample.hpp"

#include <optional>
#include <stdexcept>

namespace derivean::world {

// Inverse of surfaceIndex at a given panel interval. A column never addresses the central block.
[[nodiscard]] inline VolumeAddress columnAddress(const WorldGrid& grid, std::uint32_t radialIndex,
                                                 std::uint32_t surfaceCell) {
    if (surfaceCell >= grid.totalCellCount) {
        throw std::out_of_range("Unknown surface cell");
    }
    const auto width = grid.panelWidth;
    return {surfaceCell / (width * width), {surfaceCell % width, surfaceCell / width % width, radialIndex}};
}

[[nodiscard]] bool validAddress(const WorldGrid& grid, const VolumeAddress& address) noexcept;
[[nodiscard]] bool validPartition(const WorldGrid& grid, const VolumePartition& partition);
[[nodiscard]] bool splitVolume(const WorldGrid& grid, VolumePartition& partition, const VolumeAddress& address,
                               Division division);
// Merge the selected leaf and its direct siblings only when none is subdivided.
[[nodiscard]] bool coarsenAtLeaf(const WorldGrid& grid, VolumePartition& partition, const VolumeAddress& leaf);
[[nodiscard]] std::optional<VolumeSample> sampleVolume(const WorldGrid& grid, const VolumePartition& partition,
                                                       Vector3Double direction, double depthMeters);
[[nodiscard]] double volumeCubicMeters(const WorldGrid& grid, const VolumeAddress& address);

[[nodiscard]] std::vector<double> sampleVolumeSlice(const WorldGrid& grid, double depthMeters,
                                                    const VolumePartition& partition = {});

} // namespace derivean::world

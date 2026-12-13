#include "buoyancy-load/fn/BuoyancyLoad.hpp"

#include "world-face/fn/FaceParts.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::planet {
namespace {

using Neighbors = std::array<std::uint32_t, 4>;

Neighbors adjacentCells(const world::WorldGrid& grid, std::uint32_t cell) {
    const auto width = grid.panelWidth;
    const auto column = cell % width;
    const auto row = cell / width % width;
    if (column == 0 || column + 1 == width || row == 0 || row + 1 == width) {
        return world::surfaceNeighbors(grid, cell);
    }
    return {cell - 1, cell + 1, cell - width, cell + width};
}

// Choose units independently per layer before squaring. A power of two
// preserves small differences and also lifts subnormal inputs into range.
std::optional<double> accelerationScale(std::span<const MantleResponse> responses) {
    double largest = 0.;
    for (const auto& response : responses) {
        if (!std::isfinite(response.buoyancyMetersPerSecondSquared)) {
            return {};
        }
        largest = std::max(largest, std::abs(response.buoyancyMetersPerSecondSquared));
    }
    if (largest == 0.) {
        return 1.;
    }
    return std::scalbn(1., std::min(-std::ilogb(largest), std::numeric_limits<double>::max_exponent - 1));
}

} // namespace

std::optional<ColumnValues> buoyancyWaveNumbersPerMeter(const world::WorldGrid& grid,
                                                        std::span<const MantleResponse> responses) {
    const auto count = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        count != world::surfaceCellCount(grid.panelWidth) || responses.size() != mantleLayers * count ||
        grid.cellDirections.size() != count || grid.cellAreasSquareMeters.size() != count ||
        !(grid.planetRadiusMeters > 0.) || !std::isfinite(grid.planetRadiusMeters)) {
        return {};
    }
    ColumnValues scales{}, power{}, gradientPower{};
    for (unsigned layer = 0; layer < mantleLayers; ++layer) {
        const auto scale = accelerationScale(responses.subspan(layer * count, count));
        if (!scale) {
            return {};
        }
        scales[layer] = *scale;
    }

    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        if (!(area > 0.) || !std::isfinite(area)) {
            return {};
        }
        const auto neighbors = adjacentCells(grid, cell);
        std::array<world::Vector3Double, 4> offsets{};
        std::array<ColumnValues, 4> differences{};
        for (unsigned side = 0; side < neighbors.size(); ++side) {
            offsets[side] =
                world::projectOntoTangentPlane(grid.cellDirections[neighbors[side]], grid.cellDirections[cell]);
        }
        for (unsigned layer = 0; layer < mantleLayers; ++layer) {
            const auto field = responses.subspan(layer * count, count);
            const auto sample = [&](std::uint32_t index) {
                return scales[layer] * field[index].buoyancyMetersPerSecondSquared;
            };
            const double center = sample(cell);
            power[layer] += area * center * center;
            for (unsigned side = 0; side < neighbors.size(); ++side) {
                differences[side][layer] = sample(neighbors[side]) - center;
            }
        }

        // Each across/up pair gives two directional differences. Contract
        // with the inverse Gram matrix of their projected chords on the
        // unit sphere, even at rotated seams. Average four squared norms
        // so opposite differences cannot cancel a short wave.
        for (unsigned across : {0u, 1u}) {
            for (unsigned up : {2u, 3u}) {
                const double acrossSquared = world::computeVectorLengthSquared(offsets[across]);
                const double upSquared = world::computeVectorLengthSquared(offsets[up]);
                const double crossTerm = world::computeDotProduct(offsets[across], offsets[up]);
                const double determinant = acrossSquared * upSquared - crossTerm * crossTerm;
                if (!(determinant > 0.)) {
                    return {};
                }
                const double weight = 0.25 * area / determinant;
                for (unsigned layer = 0; layer < mantleLayers; ++layer) {
                    const double horizontal = differences[across][layer];
                    const double vertical = differences[up][layer];
                    gradientPower[layer] +=
                        weight * (upSquared * horizontal * horizontal + acrossSquared * vertical * vertical -
                                  2. * crossTerm * horizontal * vertical);
                }
            }
        }
    }

    // Robinson & Monaghan (2011), (33–34), second spectral moment.
    // Our scalar Rayleigh quotient uses one RMS wave number per layer.
    // Unit-sphere gradients need one inverse radius for physical units.
    ColumnValues waveNumbers{};
    for (unsigned layer = 0; layer < mantleLayers; ++layer) {
        if (power[layer] != 0.) {
            waveNumbers[layer] = std::sqrt(gradientPower[layer] / power[layer]) / grid.planetRadiusMeters;
        }
        if (!std::isfinite(waveNumbers[layer])) {
            return {};
        }
    }
    return waveNumbers;
}

double buoyancyDepthMeters(double topDepthMeters, double thicknessMeters, double waveNumberPerMeter) {
    // Eksinchol, Rudge & Maclennan (2019), Appendix A (2). Integrate
    // (1 + k z) exp(-k z) without subtracting two terms of order 1/k.
    const double top = waveNumberPerMeter * topDepthMeters;
    const double span = waveNumberPerMeter * thicknessMeters;
    const double meanExponential = span == 0. ? 1. : -std::expm1(-span) / span;
    return thicknessMeters * std::exp(-top) * ((2. + top) * meanExponential - std::exp(-span));
}

} // namespace derivean::simulation::planet

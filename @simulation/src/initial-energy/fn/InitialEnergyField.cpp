#include "initial-energy/fn/InitialEnergyField.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Coordinates.hpp"

#include <cmath>
#include <random>

namespace derivean::simulation::planet {
namespace {

// Use the upper 25 bits of the standardized engine (C++ [rand.predef], docs/credits.md).
// Bin centres give symmetric nonzero components in (-1, 1). The sum of their
// three squares is exact in binary64, keeping rejection and draw order stable.
double unitFraction(std::mt19937_64& generator) {
    return (static_cast<double>(generator() >> 39U) + 0.5) * 0x1p-25;
}

world::Vector3Double waveDirection(std::mt19937_64& generator) {
    const auto component = [&] {
        return 2. * unitFraction(generator) - 1.;
    };
    for (;;) {
        const world::Vector3Double point{component(), component(), component()};
        if (world::computeVectorLengthSquared(point) <= 1.) {
            return world::normalizeVector(point);
        }
    }
}

// Midpoints in the grid's native coordinates. Only the six panel blocks
// need a ray, whose outward component is at least 1 / sqrt(3).
world::Vector3Double rootCenterMeters(const world::WorldGrid& grid, const world::VolumeAddress& address) {
    const auto& root = address.root;
    if (address.block == world::centerBlock) {
        const auto coordinate = [&](std::uint32_t index) {
            return grid.centerHalfWidthMeters * world::tangentCoordinate(index + 0.5, grid.panelWidth);
        };
        return {coordinate(root[0]), coordinate(root[1]), coordinate(root[2])};
    }

    const auto column = world::surfaceIndex(grid.panelWidth, address.block, root[0], root[1]);
    const auto direction = grid.cellDirections[column];
    const auto outward = world::projectAxis(direction, world::frameAxes(address.block)[2]);
    const auto [planeMeters, sphereMeters] = world::radialCoefficients(grid, root[2] + 0.5);
    return world::scaleVector(direction, planeMeters / outward + sphereMeters);
}

// A periodic triangle with its peak at a quarter cycle. The odd cubic
// fixes both extrema with zero slope and is monotone between them.
double waveValue(double cycles) {
    const double fromPeak = cycles - 0.25;
    const double triangle = 1. - 4. * std::abs(fromPeak - std::round(fromPeak));
    return 0.5 * triangle * (3. - triangle * triangle);
}

} // namespace

InitialEnergyField initialEnergyField(std::uint64_t seed) {
    std::mt19937_64 generator{seed};
    InitialEnergyField field;
    // Scenario wavelengths span 3600 to 6400 km. The shortest still exceeds
    // twice the thickest occupied shell interval (1592.75 km).
    double wavelengthMeters = 3'600'000.;
    for (auto& wave : field.waves) {
        wave.cyclesPerMeter = world::scaleVector(waveDirection(generator), 1. / wavelengthMeters);
        wave.phaseCycles = unitFraction(generator);
        wavelengthMeters += 400'000.;
    }
    return field;
}

std::int32_t initialEnergyOffset(const InitialEnergyField& field, const world::WorldGrid& grid,
                                 const world::VolumeAddress& address) {
    const auto center = rootCenterMeters(grid, address);
    double sum = 0.;
    for (const auto& wave : field.waves) {
        sum += waveValue(world::computeDotProduct(center, wave.cyclesPerMeter) + wave.phaseCycles);
    }
    // Eight waves at 128 counts each. Quantize once after superposition.
    return static_cast<std::int32_t>(std::round(128. * sum));
}

} // namespace derivean::simulation::planet

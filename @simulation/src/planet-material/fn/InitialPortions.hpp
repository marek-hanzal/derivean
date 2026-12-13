#pragma once

#include "initial-energy/fn/InitialEnergyField.hpp"
#include "planet-material/constant/InitialEnergy.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-flux/fn/PreparedProportion.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::simulation::planet::assembly {

constexpr std::size_t metal = 0;
constexpr std::size_t silicate = 1;

// Wang et al. (2018), section 4.1 and table 3. Use only the core mass fraction.
constexpr auto metalMassKilograms = planetMassKilograms * 325 / 1'000;
constexpr std::array componentMassKilograms{metalMassKilograms, planetMassKilograms - metalMassKilograms};
constexpr auto exterior = componentMassKilograms.size();

// Dziewonski & Anderson (1981), PREM Table I, density in g/cm³ at the two
// outer silicate midpoints. Cancel the common denominator 10,000 × 128.
// Only the contrast is borrowed. All three deeper layers share one weight
// and all four share one silicate mass budget on this hot, dry planet.
constexpr std::uint32_t surfaceLayer = 3;
static_assert(referenceRadiiMeters[surfaceLayer - 1] == planetReferenceRadiusMeters * 15 / 16 &&
              referenceRadiiMeters[surfaceLayer] == planetReferenceRadiusMeters * 63 / 64 &&
              referenceRadiiMeters[surfaceLayer + 1] == planetReferenceRadiusMeters);
constexpr unsigned surfaceDensityWeight = 26'910 * 128 + 6'924 * 127;
constexpr unsigned basalDensityWeight = 71'089 * 128 - 38'045 * 123;

// Use the common fractional precision for apportionment. Then both local mass
// and energy counts are exact integer products, even at a rounding boundary.
static_assert(world::massFractionBits >= world::internalEnergyFractionBits);
constexpr world::QuantityCount massUnitsPerKilogram = world::UnsignedCount{1}
                                                      << static_cast<unsigned>(world::internalEnergyFractionBits);
constexpr world::QuantityCount massCountsPerUnit =
    world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits - world::internalEnergyFractionBits);
static_assert(planetMassKilograms * massUnitsPerKilogram > 0);

constexpr int energyIncrementJoulesPerKilogram = 64;
constexpr int maximumOffset = 1024;
static_assert(2 * maximumOffset * energyIncrementJoulesPerKilogram == maximumEnergyDeviationJoulesPerKilogram);
// Even the worst signed sum over the planet fits before multiplication by 64.
static_assert(planetMassKilograms * massUnitsPerKilogram * (2 * maximumOffset) > 0);

inline bool referenceGeometry(const world::WorldGrid& grid) {
    return grid.planetRadiusMeters == planetReferenceRadiusMeters &&
           std::ranges::equal(grid.sphericalRadiiMeters, referenceRadiiMeters);
}

inline std::size_t materialInPlane(const world::WorldGrid& grid, std::uint32_t block, std::uint32_t plane) {
    if (block == world::centerBlock || plane < grid.transitionIntervals) {
        return metal;
    }
    return grid.sphericalRadiiMeters[plane - grid.transitionIntervals] < planetReferenceRadiusMeters ? silicate
                                                                                                     : exterior;
}

template <class Visit> bool visitRoots(const world::WorldGrid& grid, Visit visit) {
    // In storage order, including all Cartesian planes that a column scan would miss.
    for (std::uint32_t block = 0; block <= world::centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < world::intervalCount(grid, block, 2); ++plane) {
            const auto material = materialInPlane(grid, block, plane);
            for (std::uint32_t row = 0; row < grid.panelWidth; ++row) {
                for (std::uint32_t column = 0; column < grid.panelWidth; ++column) {
                    if (!visit(world::VolumeAddress{block, {column, row, plane}}, material)) {
                        return false;
                    }
                }
            }
        }
    }
    return true;
}

template <class Visit>
bool visitInitialPortions(const world::WorldGrid& grid, std::optional<std::uint64_t> seed, Visit visit) {
    if (!referenceGeometry(grid)) {
        return false;
    }
    // The six transition panels differ only by a rigid rotation. Their metric
    // bounds and quadrature in world::volumeCubicMeters depend on the three
    // root coordinates alone. Spherical sectors use their own stored cell areas.
    const std::size_t width = grid.panelWidth;
    std::vector<double> transitionVolumes(width * width * grid.transitionIntervals);
    const auto volumeAt = [&](const world::VolumeAddress& address) {
        const auto [column, row, plane] = address.root;
        if (address.block == world::centerBlock || plane >= grid.transitionIntervals) {
            return world::volumeCubicMeters(grid, address);
        }
        auto& volume = transitionVolumes[(plane * width + row) * width + column];
        if (address.block == 0) {
            volume = world::volumeCubicMeters(grid, address);
        }
        return volume;
    };

    // Every base volume here is large enough that 2^-32 m³ captures all binary64
    // bits. Sum these weights exactly so no rounded global volume is fed back.
    std::array<world::UnsignedCount, componentMassKilograms.size()> totals{};
    std::vector<world::UnsignedCount> cumulative;
    cumulative.reserve(grid.totalCellCount * (grid.transitionIntervals + grid.sphericalRadiiMeters.size() - 2) +
                       width * width * width);
    const auto measure = [&](const world::VolumeAddress& address, std::size_t material) {
        if (material == exterior) {
            return true;
        }
        const double volume = volumeAt(address) * 0x1p32;
        if (!(volume > 0. && volume < 0x1p128 && std::trunc(volume) == volume)) {
            return false;
        }
        auto weight = static_cast<world::UnsignedCount>(volume);
        if (material == silicate) {
            const bool surface = address.root[2] == grid.transitionIntervals + surfaceLayer;
            if (__builtin_mul_overflow(weight, surface ? surfaceDensityWeight : basalDensityWeight, &weight)) {
                return false;
            }
        }
        if (__builtin_add_overflow(totals[material], weight, &totals[material])) {
            return false;
        }
        cumulative.push_back(totals[material]);
        return true;
    };
    if (!visitRoots(grid, measure)) {
        return false;
    }

    // Reuse the weight prefixes for exact mass prefixes. Differences of
    // rounded shares telescope, independently for each starting material.
    std::array<world::QuantityCount, componentMassKilograms.size()> previous{};
    std::array<world::QuantityCount, componentMassKilograms.size()> weightedOffsets{};
    std::vector<std::int16_t> offsets;
    const auto field = seed ? std::optional{initialEnergyField(*seed)} : std::nullopt;
    if (field) {
        offsets.reserve(cumulative.size());
    }
    if (totals[metal] == 0 || totals[silicate] == 0) {
        return false;
    }
    const std::array weightShares{world::flux::prepareProportion(totals[metal]),
                                  world::flux::prepareProportion(totals[silicate])};
    auto weight = cumulative.begin();
    const auto apportion = [&](const world::VolumeAddress& address, std::size_t material) {
        if (material == exterior) {
            return true;
        }
        const auto assigned = world::flux::proportion(componentMassKilograms[material] * massUnitsPerKilogram, *weight,
                                                      weightShares[material]);
        const auto amount = assigned - previous[material];
        if (amount <= 0) {
            return false;
        }
        *weight++ = static_cast<world::UnsignedCount>(assigned);
        previous[material] = assigned;
        if (field) {
            const auto offset = initialEnergyOffset(*field, grid, address);
            if (offset < -maximumOffset || offset > maximumOffset) {
                return false;
            }
            offsets.push_back(static_cast<std::int16_t>(offset));
            weightedOffsets[material] += amount * offset;
        }
        return true;
    };
    if (!visitRoots(grid, apportion)) {
        return false;
    }

    // Subtract the mass-weighted mean by the same prefix rule. The last
    // prefix removes the exact sum, with no planetary rounding remainder.
    const auto definitions = initialMaterialCatalog();
    std::array<world::QuantityCount, componentMassKilograms.size()> removed{};
    previous.fill(0);
    const auto prepareMaterial = [](std::size_t material) {
        return world::flux::prepareProportion(
            static_cast<world::UnsignedCount>(componentMassKilograms[material] * massUnitsPerKilogram));
    };
    const std::array massShares{prepareMaterial(metal), prepareMaterial(silicate)};
    auto mass = cumulative.begin();
    auto offset = offsets.begin();
    return visitRoots(grid, [&](const world::VolumeAddress& address, std::size_t material) {
        if (material == exterior) {
            return visit(address, {});
        }
        const auto assigned = static_cast<world::QuantityCount>(*mass++);
        const auto amount = assigned - previous[material];
        previous[material] = assigned;
        world::MaterialBalance balance{};
        if (__builtin_mul_overflow(amount, massCountsPerUnit, &balance.mass) ||
            __builtin_mul_overflow(amount, initialSpecificEnergyJoulesPerKilogram[material], &balance.internalEnergy)) {
            return false;
        }
        if (field) {
            const auto correction = world::flux::proportion(
                weightedOffsets[material], static_cast<world::UnsignedCount>(assigned), massShares[material]);
            const auto deviation = amount * *offset++ - (correction - removed[material]);
            removed[material] = correction;
            if (__builtin_add_overflow(balance.internalEnergy, deviation * energyIncrementJoulesPerKilogram,
                                       &balance.internalEnergy)) {
                return false;
            }
        }
        const world::MaterialContribution contribution{definitions[material].identity, {balance, material, 0, address}};
        return visit(address, std::span{&contribution, 1});
    });
}

} // namespace derivean::simulation::planet::assembly

#include "SimulationTestSupport.hpp"
#include "initial-energy/fn/InitialEnergyField.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

constexpr world::VolumeAddress origin{world::centerBlock, {2, 2, 2}};

void checkWave(int& failures, const world::WorldGrid& grid) {
    planet::InitialEnergyField field;
    const auto check = [&](double phaseCycles, int expected, const char* description) {
        field.waves.fill({{}, phaseCycles});
        const auto counts = planet::initialEnergyOffset(field, grid, origin);
        // Integers must match exactly. One count represents 64 J/kg.
        requireSimulationNear(failures, description, counts, expected, 0.5, "counts");
    };
    check(0., 0, "Zero field at the origin");
    check(0.25, 1024, "All crests coincide at the origin");
    check(0.75, -1024, "All troughs coincide at the origin");
    check(-1.125, -704, "Negative phase after one full cycle");
    check(2.125, 704, "Positive phase after two full cycles");

    // Each wave contributes just under half a count. Only the sum rounds.
    check(1. / 1536., 4, "Quantize once after summing eight waves");
}

void checkCoordinates(int& failures, const world::WorldGrid& grid) {
    // Stretch a test wave along X so every point lies within a quarter cycle
    // of zero. On this interval the cubic is 6t - 32t^3, with t = X / wavelength.
    constexpr double wavelengthMeters = 24'000'000.;
    planet::InitialEnergyField field;
    field.waves.fill({{1. / wavelengthMeters, 0., 0.}, 0.});
    const auto check = [&](const world::VolumeAddress& address, double coordinateMeters, const char* description) {
        const double cycles = coordinateMeters / wavelengthMeters;
        const double expected = 1024. * (6. * cycles - 32. * cycles * cycles * cycles);
        // Only final quantization may differ from the analytic value.
        requireSimulationNear(failures, description, planet::initialEnergyOffset(field, grid, address), expected, 0.5,
                              "counts");
    };

    // Width five places one centre at the origin and the last angular
    // midpoint at 36 degrees. Across the +X/+Y seam the coordinates swap.
    const double halfWidthMeters = 3'480'000. / (1. + std::sqrt(3.));
    const double angle = std::numbers::pi / 5.;
    const double transitionMeters = (halfWidthMeters / std::cos(angle) + 3'480'000.) / 2.;
    constexpr double innerMantleMeters = (3'480'000. + 4'778'250.) / 2.;
    constexpr double outerMantleMeters = (4'778'250. + 5'972'812.5) / 2.;
    constexpr double surfaceMeters = (6'271'453.125 + 6'371'000.) / 2.;
    check({0, {2, 2, 8}}, surfaceMeters, "Surface layer on the X axis");
    check(origin, 0., "Cartesian centre has no preferred ray");
    check({world::centerBlock, {0, 3, 1}}, -halfWidthMeters * std::tan(angle), "Cartesian off-axis root");
    check({0, {4, 2, 2}}, transitionMeters * std::cos(angle), "Transition on +X side of seam");
    check({2, {2, 4, 2}}, transitionMeters * std::sin(angle), "Transition on +Y side of seam");
    check({0, {4, 2, 5}}, innerMantleMeters * std::cos(angle), "Inner mantle at same angle");
    check({0, {4, 2, 6}}, outerMantleMeters * std::cos(angle), "Outer mantle on +X side of seam");
    check({2, {2, 4, 6}}, outerMantleMeters * std::sin(angle), "Outer mantle on +Y side of seam");
    check({1, {4, 2, 6}}, -outerMantleMeters * std::cos(angle), "Reversed face with negative outward axis");
}

void checkScale(int& failures) {
    const auto field = planet::initialEnergyField(42);
    // Allow rounding of direction normalization, scaling, norm and reciprocal.
    constexpr double relativeTolerance = 8. * std::numeric_limits<double>::epsilon();
    for (std::size_t index = 0; index < field.waves.size(); ++index) {
        const auto& frequency = field.waves[index].cyclesPerMeter;
        const double wavelengthMeters =
            1. / std::hypot(frequency.coordinateX, frequency.coordinateY, frequency.coordinateZ);
        const double expectedMeters = 3'600'000. + 400'000. * index;
        requireSimulationNear(failures, "Seed 42 wavelength", wavelengthMeters, expectedMeters,
                              relativeTolerance * expectedMeters, "m");
    }
}

void checkSeeds(int& failures, const world::WorldGrid& grid) {
    constexpr std::array<world::VolumeAddress, 7> roots{
        origin,        {world::centerBlock, {1, 0, 3}}, {4, {0, 0, 0}}, {5, {0, 0, 4}}, {3, {2, 0, 5}}, {0, {4, 2, 6}},
        {2, {2, 4, 6}}};
    const auto sample = [&](std::uint64_t seed, bool reverse) {
        const auto field = planet::initialEnergyField(seed);
        std::array<std::int32_t, roots.size()> counts{};
        for (std::size_t index = 0; index < roots.size(); ++index) {
            const auto position = reverse ? roots.size() - 1 - index : index;
            counts[position] = planet::initialEnergyOffset(field, grid, roots[position]);
        }
        const auto [minimum, maximum] = std::ranges::minmax(counts);
        requireSimulationCondition(failures, minimum >= -1024 && maximum <= 1024 && minimum < maximum,
                                   "Spatial variation within the unbalanced field bounds");
        return counts;
    };
    const auto reference = sample(42, false);
    requireSimulationCondition(failures, reference != sample(47, false), "Seeds 42 and 47 give different offsets");
    requireSimulationCondition(failures, reference != sample(42 + (std::uint64_t{1} << 63U), false),
                               "High seed bits participate in field construction");
    requireSimulationCondition(failures, reference == sample(42, true), "Reset and reversed root order replay exactly");
}

} // namespace

int runInitialEnergyFieldTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(5, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    requireSimulationCondition(failures, static_cast<bool>(grid), "Five-wide grid for Cartesian and seam controls");
    if (grid) {
        checkWave(failures, *grid);
        checkCoordinates(failures, *grid);
        checkScale(failures);
        checkSeeds(failures, *grid);
    }
    return failures;
}

} // namespace derivean::simulation::test

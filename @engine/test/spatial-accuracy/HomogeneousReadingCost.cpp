#include "HomogeneousReadingCost.hpp"

#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <expected>
#include <format>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using ReadingClock = std::chrono::steady_clock;
constexpr std::size_t sampleCount = 64;
constexpr std::size_t batches = 7;
constexpr std::size_t passesPerBatch = 64;
constexpr world::SpatialLayout initialLayout{{{-1, -1, -1}, {8, 8, 8}}, 2, sampleCount * 8};
constexpr world::SpatialLayout fineLayout{initialLayout.coverage, 0.5, sampleCount * 8};

template <typename Result> Result checked(std::expected<Result, std::string> reading) {
    if (!reading) {
        throw std::runtime_error(reading.error());
    }
    return *std::move(reading);
}

void checkValue(const char* quantity, double actual, double expected) {
    const double tolerance = 1e-12 * std::abs(expected);
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(
            std::format("{} observed {:.17g}, expected {:.17g} within {:.2g}", quantity, actual, expected, tolerance));
    }
}

world::Vector3Double placementMeters(std::size_t cube) {
    const std::size_t layer = cube / 16;
    return {2.0 * (cube % 4), 2.0 * ((cube / 4) % 4), 2.0 * layer};
}

world::MatterView assembleHomogeneousInventory() {
    std::array<world::MaterialPointInput, sampleCount> inputs{};
    for (std::size_t cube = 0; cube < inputs.size(); ++cube) {
        auto& input = inputs[cube];
        const auto origin = placementMeters(cube);
        input.extent.cornersMeters = {origin, world::addVectors(origin, {1, 0, 0}),
                                      world::addVectors(origin, {0, 1, 0}), world::addVectors(origin, {0, 0, 1})};
        input.components = {{1, 1}, {2, 0.5}};
        input.internalEnergyJoules = -6;
        input.momentumKilogramMetersPerSecond = {3, -1.5, 0};
    }
    return checked(world::makeMatterView(inputs, 1, initialLayout));
}

template <typename Query>
double measureQueryNanoseconds(const char* quantity, Query query, double expected, std::size_t passes = passesPerBatch,
                               std::size_t queriesPerPass = sampleCount) {
    for (std::size_t queryIndex = 0; queryIndex < queriesPerPass; ++queryIndex) {
        checkValue(quantity, query(queryIndex), expected);
    }
    std::array<double, batches> samples{};
    for (double& sample : samples) {
        const auto started = ReadingClock::now();
        double sum = 0;
        for (std::size_t pass = 0; pass < passes; ++pass) {
            for (std::size_t queryIndex = 0; queryIndex < queriesPerPass; ++queryIndex) {
                sum += query(queryIndex);
            }
        }
        const auto elapsed = std::chrono::duration<double, std::nano>(ReadingClock::now() - started);
        checkValue(quantity, sum, passes * queriesPerPass * expected);
        sample = elapsed.count() / (passes * queriesPerPass);
    }
    std::ranges::sort(samples);
    return samples[samples.size() / 2];
}

world::Vector3Double queryOriginMeters(std::size_t sequenceIndex) {
    return placementMeters((29 * sequenceIndex + 7) % sampleCount);
}

template <typename Reading> double localDensity(const Reading& point) {
    if constexpr (requires { point.sample; }) {
        return point.sample ? point.sample->densityKilogramsPerCubicMeter : 0;
    } else {
        return point.material ? point.material->densityKilogramsPerCubicMeter : 0;
    }
}

double pointDensity(const world::MatterView& view, std::size_t sequenceIndex) {
    const auto position = world::addVectors(queryOriginMeters(sequenceIndex), {0.25, 0.25, 0.25});
    const auto point = checked(world::readPosition(view, position));
    return localDensity(point);
}

void measureVolumes(const world::MatterView& view, const char* label, world::SpaceBox localBox,
                    double expectedCubicMeters) {
    const auto readBox = [&](std::size_t sequenceIndex) {
        return world::planetBox(localBox, queryOriginMeters(sequenceIndex));
    };
    std::size_t candidates = 0;
    std::size_t pieces = 0;
    for (std::size_t sequenceIndex = 0; sequenceIndex < sampleCount; ++sequenceIndex) {
        const auto box = readBox(sequenceIndex);
        const auto volume = checked(world::readVolume(view, box));
        candidates += world::candidates(*view, box).size();
        pieces += volume.contributions.size();
        checkValue("occupied volume (m^3)", volume.occupiedCubicMeters, expectedCubicMeters);
        checkValue("component mass (kg)", world::totalMassKilograms(volume), 9 * expectedCubicMeters);
        checkValue("signed internal energy (J)", volume.internalEnergyJoules, -36 * expectedCubicMeters);
        checkValue("signed Y momentum (kg m/s)", volume.momentumKilogramMetersPerSecond.coordinateY,
                   -9 * expectedCubicMeters);
    }
    const double readNanoseconds = measureQueryNanoseconds(
        "volume mass (kg)",
        [&](std::size_t sequenceIndex) {
            return world::totalMassKilograms(checked(world::readVolume(view, readBox(sequenceIndex))));
        },
        9 * expectedCubicMeters);
    std::printf("homogeneous %s | %.3f ns/read | %zu candidates, %zu clipped source contributions/%zu reads\n", label,
                readNanoseconds, candidates, pieces, sampleCount);
}

void measureLayout(const world::MatterView& view) {
    const auto pointNanoseconds = measureQueryNanoseconds(
        "point density (kg/m^3)",
        [&](std::size_t sequenceIndex) {
            return pointDensity(view, sequenceIndex);
        },
        9.0);
    std::printf("homogeneous index %.3f m | %zu tetrahedra, %zu field bytes, %zu index bytes, %zu references"
                " | %.3f ns/point\n",
                view->layout.cellWidthMeters, sampleCount, world::materialStorageBytes(*view->fields),
                world::indexStorageBytes(*view), view->entries.size(), pointNanoseconds);
    measureVolumes(view, "interior box", {{0.125, 0.125, 0.125}, {0.25, 0.25, 0.25}}, 1.0 / 512);
    // Remove a similar simplex whose edge is one quarter of the original edge.
    measureVolumes(view, "cropped simplex", {{0, 0, 0}, {0.75, 1, 1}}, (1.0 - 1.0 / 64) / 6);
}
} // namespace

bool checkHomogeneousReadingCost() try {
    const auto original = assembleHomogeneousInventory();
    const auto finer = checked(world::rebuildIndex(original, fineLayout));
    if (finer->fields != original->fields) {
        throw std::runtime_error("rebuilding the index changed retained field identity");
    }
    measureLayout(original);
    measureLayout(finer);
    const auto rebuildNanoseconds = measureQueryNanoseconds(
        "rebuilt index references",
        [&](std::size_t) {
            return static_cast<double>(checked(world::rebuildIndex(original, fineLayout))->entries.size());
        },
        sampleCount * 8, passesPerBatch, 1);
    std::printf("homogeneous rebuild 2 -> 0.5 m | %.3f us/rebuild\n", rebuildNanoseconds / 1000);
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09d homogeneous reading cost failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy

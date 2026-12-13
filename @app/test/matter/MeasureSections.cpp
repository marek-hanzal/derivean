#include "SectionReport.hpp"
#include "matter/ControlVolumes.hpp"
#include <chrono>
#include <cstdio>
#include <format>
#include <stdexcept>

namespace derivean::application::test {
using namespace simulation::test;

namespace {
world::MatterView build(const ControlPoints& points, world::SpatialLayout layout) {
    world::MatterView state;
    if (const auto result = simulation::commitMatter(state, points, layout); !result) {
        throw std::runtime_error(result.error());
    }
    return state;
}

world::SectionReading sectionAfterRebuild(const world::MatterView& state, world::SectionPlane plane) {
    const auto first = readSection(state, plane).value();
    auto layout = state->layout;
    layout.cellWidthMeters = 0.27;
    const auto rebuilt = rebuildIndex(state, layout).value();
    auto second = readSection(rebuilt, plane).value();
    if (first.fields != second.fields || first.patches != second.patches) {
        throw std::runtime_error("inconsistent section after reindexing");
    }
    return second;
}

void reportStorage(const world::MatterView& state) {
    const auto points = state->fields->extents.size();
    const auto storage = materialStorageBytes(*state->fields);
    const auto index = indexStorageBytes(*state);
    std::printf("%zu points, %.3f m grid, %zu references, fields %zu B (%.2f B/point), index %zu B (%.2f B/point)\n",
                points, state->layout.cellWidthMeters, state->entries.size(), storage, double(storage) / points, index,
                double(index) / points);
}
} // namespace

world::MatterView buildSeparatedLayers() {
    return build(separatedLayers(), controlLayout);
}

SectionReport measureSections(const world::MatterView& layers, double depth) {
    const auto band = build(inclinedLayer(), controlLayout);
    const auto totals = readVolume(layers, unitCube).value();
    const auto speed = [&](double height) {
        return readPosition(layers, {0.5, 0.5, height}).value().material.value().velocityMetersPerSecond.coordinateZ;
    };
    const auto middle = readPosition(layers, {0.5, 0.5, 0.5}).value();
    reportStorage(layers);
    reportStorage(band);
    std::printf("Layers | V %.4f / %.4f m3, mass %.3f kg, energy %.3f J, momentum %.3f kg m/s, center %s\n",
                totals.occupiedCubicMeters, totals.queryCubicMeters, totalMassKilograms(totals),
                totals.internalEnergyJoules, totals.momentumKilogramMetersPerSecond.coordinateZ,
                middle.material ? "occupied" : "empty");
    const auto voxel = readVolume(band, controlVoxel).value();
    const auto firstMass = voxel.components.at(0).kilograms;
    const auto secondMass = voxel.components.at(1).kilograms;
    std::printf("Voxel %.3f m | %.9f m3, A %.6f kg, B %.6f kg\n", controlVoxelEdgeMeters, voxel.occupiedCubicMeters,
                firstMass, secondMass);
    double totalFront = 0;
    double totalTop = 0;
    for (double left : {0.0, 1.0}) {
        const auto cube = readVolume(band, {{left, 0, 0}, {left + 1, 1, 1}}).value();
        const auto sample = readPosition(band, {left + 0.5, 0.5, 0.5}).value();
        double occupied = 0;
        for (const auto& contribution : cube.contributions) {
            if (world::pointComponents(*cube.fields, contribution.point).front().component == 1) {
                occupied += contribution.occupiedCubicMeters;
            }
        }
        const auto face = sectionAfterRebuild(band, {{left, 0, 0}, {1, 0, 0}, {0, 0, 1}, false});
        const double front = componentArea(face, 1);
        const double top = componentArea(readSection(band, {{left, 0, 1}, {1, 0, 0}, {0, 1, 0}, false}).value(), 1);
        std::printf("Cube %.0f | center %c, B %.6f m3, front %.6f m2, top %.6f m2\n", left + 1,
                    world::pointComponents(*sample.fields, sample.material.value().point).front().component == 0 ? 'A'
                                                                                                                 : 'B',
                    occupied, front, top);
        totalFront += front;
        totalTop += top;
    }
    return {sectionAfterRebuild(layers, frontSection(1, depth)),
            sectionAfterRebuild(band, frontSection(2, depth)),
            std::format("A {:.0f} kg    B {:.0f} kg    {:.1f} MJ", totals.components.at(0).kilograms,
                        totals.components.at(1).kilograms, totals.internalEnergyJoules / 1e6),
            std::format("Dole {:+.1f} m/s    Nahoře {:+.1f} m/s", speed(0.125), speed(0.875)),
            std::format("Čelní plocha B     {:.3f} m²", totalFront),
            std::format("Horní plocha B     {:.3f} m²", totalTop),
            std::format("Voxel {:.1f} cm    A {:.6f} kg    B {:.6f} kg", controlVoxelEdgeMeters * 100, firstMass,
                        secondMass)};
}

void measureIndex() {
    using Clock = std::chrono::steady_clock;
    const auto original = separatedLayers();
    ControlPoints points;
    constexpr int size = 16;
    points.reserve(size * size * size * original.size());
    for (int column = 0; column < size; ++column) {
        for (int row = 0; row < size; ++row) {
            for (int layer = 0; layer < size; ++layer) {
                for (auto point : original) {
                    for (auto& corner : point.extent.cornersMeters) {
                        corner = world::addVectors(corner, {double(column), double(row), double(layer)});
                    }
                    points.push_back(std::move(point));
                }
            }
        }
    }
    const auto start = Clock::now();
    const auto view = build(points, {{{-1, -1, -1}, {17, 17, 17}}, 1, 1000000});
    const auto built = Clock::now();
    const auto indexed = world::rebuildIndex(view, view->layout).value();
    const auto ready = Clock::now();
    constexpr int repetitions = 4096;
    double total = 0;
    for (int query = 0; query < repetitions; ++query) {
        const int layer = query / (size * size);
        const int row = (query / size) % size;
        const auto local =
            world::planetBox({{0, 0, 0}, {0.5, 1, 1}}, {double(query % size), double(row), double(layer)});
        total += world::totalMassKilograms(world::readVolume(indexed, local).value());
    }
    const auto finished = Clock::now();
    if (std::abs(total - 750.0 * repetitions) > 1e-6) {
        throw std::runtime_error("benchmark half-volume mass mismatch");
    }
    const auto milliseconds = [](auto interval) {
        return std::chrono::duration<double, std::milli>(interval).count();
    };
    reportStorage(view);
    std::printf("Build %.3f ms | reindex %.3f ms | %d half-box queries %.3f ms, %.3f us/query | total %.3f kg\n",
                milliseconds(built - start), milliseconds(ready - built), repetitions, milliseconds(finished - ready),
                1000 * milliseconds(finished - ready) / repetitions, total);
}
} // namespace derivean::application::test

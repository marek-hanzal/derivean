#include "PeakReadingCase.hpp"

#include "SpatialReadingFixtures.hpp"
#include "matter-field/schema/ComponentDensity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <format>
#include <future>
#include <latch>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::fixtures {
namespace {
using FieldBits = std::vector<std::uint64_t>;

FieldBits authoritativeBits(const world::MaterialFields& fields) {
    FieldBits result{fields.revision,
                     fields.extents.size(),
                     fields.componentOffsets.size(),
                     fields.components.size(),
                     fields.internalEnergyJoules.size(),
                     fields.momentumKilogramMetersPerSecond.size(),
                     fields.fieldGradientRanges.size(),
                     fields.fieldGradients.size()};
    const auto appendReal = [&](double value) {
        result.push_back(std::bit_cast<std::uint64_t>(value));
    };
    const auto appendVector = [&](world::Vector3Double vector) {
        appendReal(vector.coordinateX);
        appendReal(vector.coordinateY);
        appendReal(vector.coordinateZ);
    };
    for (const auto& extent : fields.extents) {
        for (const auto& corner : extent.cornersMeters) {
            appendVector(corner);
        }
    }
    result.insert(result.end(), fields.componentOffsets.begin(), fields.componentOffsets.end());
    for (const auto& component : fields.components) {
        result.push_back(component.component);
        appendReal(component.kilograms);
    }
    for (const double energy : fields.internalEnergyJoules) {
        appendReal(energy);
    }
    for (const auto& momentum : fields.momentumKilogramMetersPerSecond) {
        appendVector(momentum);
    }
    for (const auto& range : fields.fieldGradientRanges) {
        result.insert(result.end(), {range.point, range.offset, range.count});
    }
    for (const auto& gradient : fields.fieldGradients) {
        result.insert(result.end(), {static_cast<std::uint64_t>(gradient.quantity), gradient.component});
        appendVector(gradient.derivativePerMeter);
    }
    return result;
}

double samplePeakDensity(const world::MatterView& view, double locationMeters) {
    const auto point = checked(world::readPosition(view, {locationMeters, 0.37, 0.63}), "peak observation row");
    require(point.fields == view->fields, "point on observation row changed the retained fields");
    if (point.sample) {
        for (const auto& density : point.sample->components) {
            if (density.component == peakComponent) {
                return density.kilogramsPerCubicMeter;
            }
        }
    }
    return 0;
}

double defaultApexBackgroundDensity(const world::MatterView& view) {
    constexpr world::Vector3Double apex{peakCoordinateMeters, 0.25, 0.5};
    const auto point = checked(world::readPosition(view, apex), "default discontinuity trace");
    require(point.fields == view->fields && point.material && point.sample && !point.towardDirection,
            "default discontinuity point must retain its source and select an incident trace");
    const auto density =
        std::ranges::find(point.sample->components, backgroundComponent, &world::ComponentDensity::component);
    require(density != point.sample->components.end(), "default discontinuity trace omitted the background");
    return density->kilogramsPerCubicMeter;
}

using PhysicalReads = std::array<double, 10>;

PhysicalReads stableReads(const world::MatterView& source) {
    const auto region = peakBox(0.319, 0.374);
    const auto volume = checked(world::readVolume(source, region), "read retained peak crop");
    const world::RangeRequest request{world::RangeQuantity::componentDensity, peakComponent,
                                      peakDensityToleranceKilogramsPerCubicMeter, 1.0};
    const auto range = checked(world::readRange(source, region, request), "read retained peak bounds");
    require(range.minimum && range.maximum && volume.fields == source->fields && range.fields == source->fields,
            "stable crop reads did not retain the same inventory and bounded extrema");
    return {volume.occupiedCubicMeters,
            world::totalMassKilograms(volume),
            volume.internalEnergyJoules,
            range.minimum->lower,
            range.minimum->upper,
            range.maximum->lower,
            range.maximum->upper,
            range.maximum->positionMeters.coordinateX,
            samplePeakDensity(source, peakCoordinateMeters),
            defaultApexBackgroundDensity(source)};
}

using PhysicalReadBits = std::array<std::uint64_t, PhysicalReads{}.size()>;

PhysicalReadBits readBits(const PhysicalReads& physicalReads) {
    PhysicalReadBits result;
    std::ranges::transform(physicalReads, result.begin(), [](double value) {
        return std::bit_cast<std::uint64_t>(value);
    });
    return result;
}
} // namespace

void checkPeakReadStability(const world::MatterView& source) {
    const auto before = authoritativeBits(*source->fields);
    const auto reference = stableReads(source);
    require(!source->fields->fieldGradients.empty(), "the stability check must exercise committed gradients");
    checkPeakAcceptance(source, peakCoordinateMeters);
    require(readBits(stableReads(source)) == readBits(reference),
            "observation and evaluation changed bitwise results on the same source");

    constexpr double movedPeakMeters = 0.62;
    const auto moved = checked(world::makeMatterView(peakInputs(movedPeakMeters, {}), peakRevision, peakLayout(0.25)),
                               "commit moved peak for acceptance");
    const auto movedBits = authoritativeBits(*moved->fields);
    checkPeakAcceptance(moved, movedPeakMeters);
    require(authoritativeBits(*moved->fields) == movedBits,
            "the moved peak's stored fields changed with observation or evaluation");

    const auto finer = checked(world::rebuildIndex(source, peakLayout(0.125)), "rebuild peak index");
    require(finer->entries.size() != source->entries.size() && finer->fields == source->fields &&
                finer->fields->revision == peakRevision,
            "index rebuild must change the layout and preserve exact field identity and revision");
    require(readBits(stableReads(finer)) == readBits(reference), "reindex changed the bitwise peak reads");

    auto inputs = peakInputs(peakCoordinateMeters, {});
    std::ranges::reverse(inputs);
    const auto reversed =
        checked(world::makeMatterView(inputs, peakRevision, peakLayout(0.25)), "commit reversed inputs");
    compare(defaultApexBackgroundDensity(reversed), 3, peakDensityToleranceKilogramsPerCubicMeter,
            "default positive X trace at reversed discontinuity (kg/m^3)");
    const auto reordered = stableReads(reversed);
    for (std::size_t quantity = 0; quantity < reference.size(); ++quantity) {
        compare(reordered[quantity], reference[quantity], 1e-10,
                std::format("physical read {} after reversing input order", quantity));
    }

    std::latch ready(2);
    const auto worker = [&](const world::MatterView& view) {
        ready.arrive_and_wait();
        for (int repeat = 0; repeat < 3; ++repeat) {
            require(readBits(stableReads(view)) == readBits(reference), "parallel read disagrees with serial baseline");
        }
    };
    auto parallel = std::async(std::launch::async, worker, finer);
    worker(source);
    parallel.get();
    require(authoritativeBits(*source->fields) == before && authoritativeBits(*finer->fields) == before,
            "reading or reindexing mutated persisted field columns");
    std::printf("peak stability | %zu/%zu index references, reversed input, two concurrent readers\n",
                source->entries.size(), finer->entries.size());
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures

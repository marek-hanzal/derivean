#include "PartitionBudgetChecks.hpp"
#include "../spatial-accuracy/SpatialReadingFixtures.hpp"
#include "interaction-transfer/fn/ContactFootprint.hpp"
#include "interaction-transfer/fn/PartitionContactFluxes.hpp"
#include "interaction-transfer/schema/SelectedContactFlux.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <format>
#include <string>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
namespace transfer = simulation::transfer::detail;
using simulation::time::ExactSeconds;
using spatialAccuracy::fixtures::checked;
using spatialAccuracy::fixtures::require;

void checkSparsePartition(bool fractionalCrop) {
    constexpr unsigned windows = 4095;
    const world::ContactPolygon whole{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}};
    const world::ContactPolygon crop{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 2, 0}};
    const auto wholeBounds = transfer::exactContactBounds(whole);
    const auto cropBounds = transfer::exactContactBounds(crop);
    const ExactSeconds oneThird = ExactSeconds(1) / 3;
    const world::ExactPosition wholeCenter{2 * oneThird, 2 * oneThird, 0};
    const world::ExactPosition cropCenter{4 * oneThird / 3, 7 * oneThird / 3, 0};
    std::vector<transfer::SelectedContactFlux> selected;
    selected.reserve(windows + 1);
    for (unsigned index = 0; index < windows; ++index) {
        selected.push_back({{0, 1, index, index + 1, 2, wholeCenter, {}, 1, 0, {}}, wholeBounds, whole, true});
    }
    const ExactSeconds cropBegin = fractionalCrop ? oneThird : ExactSeconds(0);
    const ExactSeconds cropEnd = fractionalCrop ? 2 * oneThird : ExactSeconds(1);
    selected.push_back({{0, 1, cropBegin, cropEnd, 1.5, cropCenter, {}, 1, 0, {}}, cropBounds, crop, true});
    if (fractionalCrop) {
        std::ranges::reverse(selected);
    }

    std::vector<ExactSeconds> boundaries{0};
    if (fractionalCrop) {
        boundaries.push_back(cropBegin);
        boundaries.push_back(cropEnd);
    }
    for (unsigned second = 1; second <= windows; ++second) {
        boundaries.push_back(second);
    }
    const auto start = std::chrono::steady_clock::now();
    const auto transfers =
        checked(transfer::partitionContactFluxes(std::move(selected)), "partition the sparse 4096 proposals");
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start);
    require(transfers.size() == boundaries.size() - 1,
            std::format("sparse partition emitted {} windows, expected {}", transfers.size(), boundaries.size() - 1));
    ExactSeconds energyJoules = 0;
    for (std::size_t window = 0; window < transfers.size(); ++window) {
        const auto& flux = transfers[window];
        require(
            flux.beginSeconds == boundaries[window] && flux.endSeconds == boundaries[window + 1] &&
                flux.areaSquareMeters == 2 && flux.positionMeters == wholeCenter &&
                flux.internalEnergyJoulesPerSquareMeterSecond == 1,
            std::format("sparse window {} changed its declared bounds, 2 m² area, centroid or 1 W/m² rate", window));
        energyJoules += flux.areaSquareMeters * flux.internalEnergyJoulesPerSquareMeterSecond *
                        (flux.endSeconds - flux.beginSeconds);
    }
    require(energyJoules == 8190,
            std::format("sparse partition transferred {} J, expected 8190 J", energyJoules.str()));
    std::printf("partition budget | 4096 proposals, %zu windows, 8190 J, %.3f ms\n", transfers.size(), elapsed.count());
}

void checkDensePartitionLimit() {
    // All crops share the same exact time interior. Separate rectangular footprints in one plane
    // make each of the 65,703 patch comparisons cheap and keep subdivision out of this control.
    constexpr unsigned overLimit = 363;
    std::vector<world::ContactPolygon> polygons;
    std::vector<transfer::SelectedContactFlux> selected;
    polygons.reserve(overLimit);
    selected.reserve(overLimit);
    const world::ExactPosition::value_type half{1, 2};
    for (unsigned crop = 0; crop < overLimit; ++crop) {
        const unsigned left = 2 * crop;
        const unsigned right = left + 1;
        const auto& polygon =
            polygons.emplace_back(world::ContactPolygon{{left, 0, 0}, {right, 0, 0}, {right, 1, 0}, {left, 1, 0}});
        selected.push_back({{0, 1, 0, 1, 1, {left + half, half, 0}, {}, 1, 0, {}},
                            transfer::exactContactBounds(polygon),
                            polygon,
                            true});
    }

    const auto rejected = transfer::partitionContactFluxes(selected);
    require(!rejected && rejected.error().find("work limit exhausted") != std::string::npos,
            "363 simultaneous crops (65703 comparisons) did not reject at the partition work limit");
    selected.pop_back();
    const auto accepted = checked(transfer::partitionContactFluxes(selected), "partition 362 simultaneous crops");
    require(accepted.size() == overLimit - 1, "362 simultaneous crops (65341 comparisons) lost a disjoint patch");
    // A second pair uses one comparison and one subtraction. After both, 193 emissions fit.
    constexpr unsigned allowedWindows = 193;
    const world::ContactPolygon whole{{0, 0, 0}, {2, 0, 0}, {0, 2, 0}};
    const world::ContactPolygon crop{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 2, 0}};
    const auto wholeBounds = transfer::exactContactBounds(whole);
    const auto cropBounds = transfer::exactContactBounds(crop);
    const world::ExactPosition::value_type twoThirds{2, 3};
    const world::ExactPosition wholeCenter{twoThirds, twoThirds, 0};
    const world::ExactPosition cropCenter{world::ExactPosition::value_type{4, 9},
                                          world::ExactPosition::value_type{7, 9}, 0};
    selected.push_back({{2, 3, 0, 1, 1.5, cropCenter, {}, 1, 0, {}}, cropBounds, crop, true});
    for (unsigned index = 0; index < allowedWindows; ++index) {
        selected.push_back({{2, 3, index, index + 1, 2, wholeCenter, {}, 1, 0, {}}, wholeBounds, whole, true});
    }
    const auto exactLimit =
        checked(transfer::partitionContactFluxes(selected), "use exactly 65536 partition operations");
    require(exactLimit.size() == overLimit - 1 + allowedWindows, "exact work limit lost an emitted window");
    selected.push_back(
        {{2, 3, allowedWindows, allowedWindows + 1, 2, wholeCenter, {}, 1, 0, {}}, wholeBounds, whole, true});
    const auto afterLimit = transfer::partitionContactFluxes(std::move(selected));
    require(!afterLimit && afterLimit.error().find("work limit exhausted") != std::string::npos,
            "partition accepted an emitted piece after its shared work limit of 65536");
    std::puts("partition budget | 65341 comparisons and 65536 total operations accepted, "
              "65703 comparisons and 65537 total operations rejected");
}
} // namespace

bool checkPartitionBudget() {
    try {
        checkSparsePartition(false);
        checkSparsePartition(true);
        checkDensePartitionLimit();
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "interaction partition budget: %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::engine::test::interaction

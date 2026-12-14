// One workload owns the fixture, equality checks and timings on the same immutable view (313 lines).

#include "InteractionCosts.hpp"

#include "interaction-neighborhood/fn/ReadInteractionNeighborhood.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <expected>
#include <format>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <psapi.h>
#else
#include <sys/resource.h>
#endif

namespace derivean::engine::test::interaction {
namespace {
using namespace world;
namespace interval = simulation::interval;
namespace transfer = simulation::transfer;
constexpr Vector3Double originMeters{6'371'000.5, 128, 6'371'000.5};
constexpr double heatRateJoulesPerSquareMeterSecond = 2;
constexpr unsigned durationSeconds = 2;
constexpr double energyToleranceJoules = 4e-10;
constexpr unsigned batches = 5;
constexpr unsigned repetitions = 8;

template <class Result> Result checked(std::expected<Result, std::string> result) {
    if (!result) {
        throw std::runtime_error(std::move(result.error()));
    }
    return *std::move(result);
}

std::size_t peakResidentBytes() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS counters{};
    if (!K32GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
        throw std::runtime_error("unable to read process peak working set");
    }
    return counters.PeakWorkingSetSize;
#else
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) {
        throw std::runtime_error("unable to read process peak resident memory");
    }
#if defined(__APPLE__)
    return static_cast<std::size_t>(usage.ru_maxrss);
#else
    return static_cast<std::size_t>(usage.ru_maxrss) * 1024;
#endif
#endif
}

template <class Operation> double measureMicroseconds(Operation operation) {
    const auto expected = operation();
    std::array<double, batches> samples{};
    for (auto& sample : samples) {
        const auto started = std::chrono::steady_clock::now();
        std::size_t sum = 0;
        for (unsigned repeat = 0; repeat < repetitions; ++repeat) {
            sum += operation();
        }
        sample =
            std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - started).count() / repetitions;
        if (sum != expected * repetitions) {
            throw std::runtime_error("timed spatial operation changed its output size");
        }
    }
    std::ranges::sort(samples);
    return samples[batches / 2];
}

MaterialPointInput makeBank(double sideMeters, double heightMeters, double gapMeters) {
    const auto base = addVectors(originMeters, {0, 0, gapMeters});
    const MaterialVolume extent{{base, addVectors(base, {sideMeters, 0, 0}), addVectors(base, {0, sideMeters, 0}),
                                 addVectors(base, {0, 0, heightMeters})}};
    const auto volume = materialVolumeCubicMeters(extent);
    return {extent, {{1, 8 * volume}}, 128 * volume, {}};
}

MatterView makeFixture(double gapMeters) {
    const std::array banks{makeBank(2, -1.5, 0), makeBank(1, 1.5, gapMeters)};
    return checked(makeMatterView(
        banks, 41, {{addVectors(originMeters, {-4, -4, -4}), addVectors(originMeters, {4, 4, 4})}, 0.5, 6000}));
}

MatterRefinement splitOtherBank(const MatterView& view) {
    std::vector<std::uint32_t> owners(view->fields->extents.size() - 1);
    std::iota(owners.begin(), owners.end(), 1U);
    return checked(
        refineMatter(view, owners, {.angularMomentumOriginMeters = originMeters, .resolutionMeters = {1, 1, 32}}));
}

std::vector<std::uint32_t> directCandidates(const MatterView& view) {
    std::vector<std::uint32_t> owners;
    const auto& corners = view->fields->extents[0].cornersMeters;
    for (std::size_t face = 0; face < corners.size(); ++face) {
        const auto first = corners[(face + 1) % corners.size()];
        const auto second = corners[(face + 2) % corners.size()];
        const auto third = corners[(face + 3) % corners.size()];
        const auto faceCandidates = candidates(*view, closedIndexSearch(volumeBounds({{first, second, third, first}})));
        owners.insert(owners.end(), faceCandidates.begin(), faceCandidates.end());
    }
    std::ranges::sort(owners);
    const auto duplicates = std::ranges::unique(owners);
    owners.erase(duplicates.begin(), duplicates.end());
    std::erase(owners, 0U);
    return owners;
}

std::size_t sharedPatchCount(const MatterContactReading& reading) {
    return std::ranges::count_if(reading.patches, [](const auto& patch) {
        return patch.oppositePoint.has_value();
    });
}

std::vector<transfer::RefinementFluxPoint> settle(const transfer::RefinementContactSelection& selection,
                                                  const MatterContactReading& reading) {
    const auto& view = selection.source;
    const auto root = interval::rootInterval(view->fields->revision);
    std::vector<transfer::RefinementFlux> fluxes;
    for (const auto& patch : reading.patches) {
        if (patch.oppositePoint) {
            fluxes.push_back({reading.point,
                              *patch.oppositePoint,
                              root,
                              root,
                              {},
                              heatRateJoulesPerSquareMeterSecond,
                              0,
                              {},
                              selection});
        }
    }
    return checked(transfer::resolveRefinementFluxes(view, root, {0, durationSeconds}, fluxes));
}

bool sameContacts(const MatterContactReading& direct, const MatterContactReading& searched) {
    const auto density = [](const MaterialFieldSample& sample) {
        return sample.densityKilogramsPerCubicMeter;
    };
    return direct.fields == searched.fields && direct.point == searched.point &&
           direct.exactCentroidsMeters == searched.exactCentroidsMeters &&
           direct.exactPolygonsMeters == searched.exactPolygonsMeters &&
           std::ranges::equal(direct.patches, searched.patches, [&](const auto& first, const auto& second) {
               return first.oppositePoint == second.oppositePoint && first.polygonMeters == second.polygonMeters &&
                      first.areaSquareMeters == second.areaSquareMeters &&
                      first.positionMeters == second.positionMeters &&
                      first.outwardUnitNormal == second.outwardUnitNormal &&
                      first.ownerState.densityKilogramsPerCubicMeter ==
                          second.ownerState.densityKilogramsPerCubicMeter &&
                      first.oppositeState.transform(density) == second.oppositeState.transform(density);
           });
}

double checkTransfer(const transfer::RefinementContactSelection& selection, const MatterContactReading& direct,
                     const simulation::InteractionNeighborhood& searched, double expectedArea) {
    const auto& view = selection.source;
    if (searched.matter != view || searched.query.supportMeters.lowerMeters != selection.region.lowerMeters ||
        searched.query.supportMeters.upperMeters != selection.region.upperMeters ||
        !sameContacts(direct, searched.contacts)) {
        throw std::runtime_error("direct and sphere-assisted reads disagree on contact area, topology, or traces");
    }
    const auto directChanges = settle(selection, direct);
    const auto sphereChanges = settle(selection, searched.contacts);
    if (!std::ranges::equal(directChanges, sphereChanges, [](const auto& first, const auto& second) {
            return first.point == second.point &&
                   first.material.extent.cornersMeters == second.material.extent.cornersMeters &&
                   first.material.components == second.material.components &&
                   first.material.momentumKilogramMetersPerSecond == second.material.momentumKilogramMetersPerSecond &&
                   first.material.internalEnergyJoules == second.material.internalEnergyJoules &&
                   std::ranges::equal(first.material.fieldGradients, second.material.fieldGradients,
                                      [](const auto& left, const auto& right) {
                                          return left.quantity == right.quantity && left.component == right.component &&
                                                 left.derivativePerMeter == right.derivativePerMeter;
                                      });
        })) {
        throw std::runtime_error("direct and sphere-assisted settlements disagree on material replacements");
    }
    double area = 0;
    double receiverEnergyGain = 0;
    double donorEnergyChange = 0;
    for (const auto& patch : direct.patches) {
        if (patch.oppositePoint) {
            area += patch.areaSquareMeters;
        }
    }
    for (const auto& change : directChanges) {
        const auto& fields = *view->fields;
        if (!std::ranges::equal(change.material.components, pointComponents(fields, change.point)) ||
            change.material.momentumKilogramMetersPerSecond != fields.momentumKilogramMetersPerSecond[change.point] ||
            change.material.extent.cornersMeters != fields.extents[change.point].cornersMeters) {
            throw std::runtime_error("energy-only transfer changed mass, momentum or occupied support");
        }
        const double difference = change.material.internalEnergyJoules - fields.internalEnergyJoules[change.point];
        (change.point == direct.point ? donorEnergyChange : receiverEnergyGain) += difference;
    }
    const double expectedJoules = expectedArea * heatRateJoulesPerSquareMeterSecond * durationSeconds;
    const auto maximumError =
        std::max(std::abs(receiverEnergyGain - expectedJoules), std::abs(donorEnergyChange + expectedJoules));
    if (area != expectedArea || maximumError > energyToleranceJoules || directChanges.empty() != (area == 0)) {
        throw std::runtime_error(std::format(
            "area {:.17g} m², expected {:.17g} m², receiver {:.17g} J, donor {:.17g} J, "
            "expected ±{:.17g} J within {:.3g} J",
            area, expectedArea, receiverEnergyGain, donorEnergyChange, expectedJoules, energyToleranceJoules));
    }
    return maximumError;
}

void measureFixture(const char* label, const MatterView& view, double expectedArea) {
    const simulation::InteractionNeighborhoodQuery query{0, addVectors(originMeters, {1, 1, -0.75}), 3,
                                                         volumeBounds(view->fields->extents[0])};
    const transfer::RefinementContactSelection selection{view, query.supportMeters};
    const auto readDirect = [&] {
        return checked(readMatterContactsWithExactCentroids(view, query.owner, query.supportMeters));
    };
    const auto readWithSphere = [&] {
        return checked(simulation::readInteractionNeighborhood(view, query));
    };
    const auto readSphere = [&] {
        return checked(readMatterSphere(view, query.centerMeters, query.searchRadiusMeters));
    };
    const auto direct = readDirect();
    const auto searched = readWithSphere();
    const auto sphere = readSphere();
    if (sphere.hits.size() != view->fields->extents.size() ||
        !std::ranges::all_of(sphere.hits, &MatterSphereHit::positiveVolume)) {
        throw std::runtime_error("cost fixture sphere must cover every owner");
    }
    const double energyError = checkTransfer(selection, direct, searched, expectedArea);
    const double indexMicroseconds = measureMicroseconds([&] {
        return checked(rebuildIndex(view, view->layout))->entries.size();
    });
    const double directSearchMicroseconds = measureMicroseconds([&] {
        return directCandidates(view).size();
    });
    const double sphereSearchMicroseconds = measureMicroseconds([&] {
        return readSphere().hits.size();
    });
    const double directReadMicroseconds = measureMicroseconds([&] {
        return readDirect().patches.size();
    });
    const double sphereReadMicroseconds = measureMicroseconds([&] {
        return readWithSphere().contacts.patches.size();
    });
    const double directTransferMicroseconds = measureMicroseconds([&] {
        return settle(selection, readDirect()).size();
    });
    const double sphereTransferMicroseconds = measureMicroseconds([&] {
        return settle(selection, readWithSphere().contacts).size();
    });
    std::printf("interaction costs %s | owners %zu, candidates direct %zu sphere %zu (%zu volume/touch hits), "
                "occupied patches %zu, area %.17g m², maximum transfer error %.3g J, material/index %zu/%zu bytes, "
                "process peak %zu bytes\n",
                label, view->fields->extents.size(), directCandidates(view).size(), sphere.candidates.size() - 1,
                sphere.hits.size() - 1, sharedPatchCount(direct), expectedArea, energyError,
                materialStorageBytes(*view->fields), indexStorageBytes(*view), peakResidentBytes());
    std::printf("interaction costs %s | median µs, rebuild index %.3f, direct search/read/transfer %.3f/%.3f/%.3f, "
                "sphere search/read/transfer %.3f/%.3f/%.3f\n",
                label, indexMicroseconds, directSearchMicroseconds, directReadMicroseconds, directTransferMicroseconds,
                sphereSearchMicroseconds, sphereReadMicroseconds, sphereTransferMicroseconds);
}
} // namespace

bool checkInteractionCosts() {
    try {
        const auto homogeneous = makeFixture(0);
        measureFixture("homogeneous", homogeneous, 0.5);
        auto refined = homogeneous;
        std::size_t peakCandidateBytes = 0;
        const auto started = std::chrono::steady_clock::now();
        for (unsigned level = 0; level < 6; ++level) {
            const auto split = splitOtherBank(refined);
            peakCandidateBytes = std::max(peakCandidateBytes, split.work.peakCandidateBytes);
            refined = split.matter;
        }
        std::printf("interaction costs refined | six partition changes %.3f µs, peak candidate %zu bytes\n",
                    std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - started).count(),
                    peakCandidateBytes);
        measureFixture("refined", refined, 0.5);
        measureFixture("open gap", makeFixture(0.05), 0);
        return true;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "interaction costs failed: %s\n", error.what());
        return false;
    }
}
} // namespace derivean::engine::test::interaction

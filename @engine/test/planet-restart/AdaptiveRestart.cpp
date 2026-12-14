#include "AdaptiveRestart.hpp"
#include "AffineBody.hpp"
#include "RestartFiles.hpp"
#include "calculation-acceptance/CompletionOrder.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <array>
#include <cstdio>

namespace derivean::engine::test::planetRestart {
namespace {
namespace clock = simulation::time;
using planetChecks::checked;
constexpr planetArchive::GraphSchema affineGraph{0x414646494e455250, 1};
constexpr planetArchive::Metadata affineOrigin{11, 42, 1, 0, 0.25};
constexpr std::array<std::size_t, 5> confirmedLayers{0, 1, 3, 0, 3};

void saveAffine(const std::filesystem::path& path, const AffineStore::Sample& sample) {
    const planetArchive::Archive archive{affineOrigin,
                                         sample.matter->fields,
                                         sample.time,
                                         {confirmedLayers.begin(), confirmedLayers.end()},
                                         {static_cast<std::byte>(sample.continuation.energyDensityPerUnitRate)}};
    writeSave(path, checked(planetArchive::encodeArchive(archive, affineGraph)));
}

AffineStore::Sample restoreAffine(const std::filesystem::path& path) {
    const auto bytes = readSave(path);
    auto archive = checked(planetArchive::decodeArchive(bytes, affineGraph));
    require(!planetArchive::decodeArchive(bytes), "production accepted the affine control graph");
    require(archive.metadata == affineOrigin && std::ranges::equal(archive.layerByPoint, confirmedLayers) &&
                archive.continuation.size() == 1 && archive.continuation.front() != std::byte{},
            "affine replay lost origin, owner-to-layer links or its transfer continuation");
    const auto unindexed = std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(archive.matter), affineLayout, {}});
    return {checked(world::rebuildIndex(unindexed, affineLayout)),
            std::move(archive.time),
            {std::to_integer<unsigned>(archive.continuation.front())}};
}

void runInterval(AffineStore& store, OrderedBatches& queue, bool nextInterval, bool reverse) {
    const auto base = store.read();
    const auto root = simulation::interval::rootInterval(base->matter->fields->revision);
    const auto prepared = clock::prepareDayTimeSample(base->time, 1).value();
    engine::refinement::RefinementLimits limits;
    if (nextInterval) {
        // A coarser normal scale makes the receiver split the shared face along its longest in-plane edge.
        limits.matter.resolutionMeters = {1, 1, 2};
    }
    auto attempt = engine::refinement::beginRefinementSample(
        store, base, prepared, root, affineInputs(nextInterval, reverse, base->continuation), limits);
    const auto outcome = execution::executeSample(attempt, queue);
    if (!outcome) {
        throw std::runtime_error(outcome.error().reason);
    }
    require(*outcome == execution::ExecutionStatus::committed && store.read() == attempt.published,
            "affine interval did not commit its validated result");
    const auto& result = *store.read();
    constexpr unsigned expectedParents = 2;
    require(attempt.counts.refinedParents == expectedParents &&
                result.matter->fields->extents.size() == base->matter->fields->extents.size() + expectedParents &&
                result.matter->fields->revision == base->matter->fields->revision + 1 &&
                result.time.elapsedSeconds == base->time.elapsedSeconds + 1,
            std::format("affine interval split {} of {} expected parents and committed {} regions at {} s",
                        attempt.counts.refinedParents, expectedParents, result.matter->fields->extents.size(),
                        result.time.elapsedSeconds.str()));
}

void observe(const std::filesystem::path& path, const AffineStore::Sample& sample, bool record, bool reverse,
             bool transferred) {
    FieldEvidence evidence{path, record};
    observeAffineBody(evidence, sample, reverse, transferred);
    evidence.finish();
}
} // namespace

void runAdaptive(std::string_view action, const std::filesystem::path& directory) {
    const bool reference = action == "reference";
    const bool reading = action == "resume";
    require(reference || reading || action == "save", "unknown affine restart action");
    const auto file = directory / "affine.planet";
    AffineStore store{reading ? restoreAffine(file) : startAffineBody()};
    WorkQueue workers{reference ? 1U : (reading ? 4U : 2U)};
    OrderedBatches queue{workers, reading ? CompletionOrder::reverse : CompletionOrder::forward};
    if (!reading) {
        runInterval(store, queue, false, false);
    }
    observe(directory / "affine-before", *store.read(), reference, reading, false);
    if (action == "save") {
        saveAffine(file, *store.read());
        return;
    }
    runInterval(store, queue, true, reading);
    require(queue.largestBatch > 1, "affine continuation did not exercise graph evaluation order");
    observe(directory / "affine-after", *store.read(), reference, reading, true);
    std::puts("S09g affine | 3 -> 5 -> 7 regions, 0.5 J transferred from restored contact traces");
}
} // namespace derivean::engine::test::planetRestart

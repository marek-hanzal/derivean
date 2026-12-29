#include "planet-run/schema/PlanetModel.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sandbox-planet/fn/BuildSandboxPlanetColumns.hpp"

#include <format>
#include <optional>
#include <utility>

namespace derivean::engine::planetRun {
namespace {

PlanetModel::Result publishSnapshot(Snapshot state, const Snapshot* previous = nullptr) {
    if (!state.sample || !state.sample->columns || !state.sample->columns->grid) {
        return std::unexpected("Incomplete planet column state");
    }
    auto snapshot = std::make_shared<Snapshot>(std::move(state));
    if (previous != nullptr && previous->columns() != nullptr && snapshot->columns() != nullptr) {
        snapshot->lastInterval = planetInterval::buildCommittedInterval(
            describeRevision(*previous), describeRevision(*snapshot),
            static_cast<std::size_t>(previous->columns()->columnCount()) + 1U,
            static_cast<std::size_t>(snapshot->columns()->columnCount()) + 1U, previous->balance, snapshot->balance);
    } else {
        snapshot->lastInterval.reset();
    }
    return snapshot;
}

} // namespace

PlanetModel::Result PlanetModel::initialize(Configuration configuration, std::uint64_t runIdentity,
                                            std::stop_token cancellation, core::WorkQueue& queue) try {
    if (auto valid = checkConfiguration(configuration); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const bool isSandboxShowcase = configuration.initializationMode == PlanetInitializationMode::SandboxShowcase;
    const std::uint64_t initialStep = isSandboxShowcase ? configuration.stepCount : 0U;
    const auto boundary = simulation::time::deepTimeBoundary(initialStep, configuration.stepCount);
    if (!boundary) {
        return std::unexpected("Invalid Deep Time boundary");
    }
    const auto initialTime = resolveInitialSampleTimeForConfiguration(configuration);
    auto initialized =
        isSandboxShowcase
            ? sandboxPlanet::buildSandboxPlanetColumns(toPlanetParameters(configuration), &queue, cancellation)
            : simulation::planetEvolution::initializePlanetColumns(toPlanetParameters(configuration), cancellation);
    if (!initialized) {
        return std::unexpected(std::move(initialized.error()));
    }

    const auto balance = simulation::planetColumns::computePlanetColumnBalance(*initialized, &queue);
    const auto reference = simulation::planetColumns::computeSurfaceReference(*initialized, &queue);
    auto sharedColumns = std::make_shared<const simulation::planetColumns::PlanetColumns>(std::move(*initialized));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(sharedColumns), initialTime});
    return publishSnapshot(Snapshot{runIdentity, std::move(sample), balance, reference,
                                    simulation::planetColumns::planetColumnsInitializationVersion, std::nullopt,
                                    configuration.seed});
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

PlanetModel::Result PlanetModel::advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                         core::WorkQueue& queue, std::stop_token cancellation,
                                         PlanetRunHistory* runHistory, std::uint64_t nextPublishSequence) try {
    if (!base.sample || !base.sample->columns || !base.sample->columns->grid) {
        return std::unexpected("Planet step requires committed column state");
    }
    if (!simulation::time::validatePreparedSample(base.sample->time, prepared)) {
        return std::unexpected("Invalid planet time transition");
    }

    const simulation::planetEvolution::PlanetStepInputs inputs{
        .workQueue = &queue,
        .cancellation = cancellation,
        .historyLedger = runHistory ? &runHistory->ledger : nullptr,
        .historyRunIdentifier = base.runIdentity,
        .historyPublishSequence = nextPublishSequence,
        .precomputedCommittedBalance = &base.balance,
    };
    auto step = simulation::planetEvolution::advancePlanetColumns(*base.sample->columns, prepared.physical, inputs);
    if (!step) {
        return std::unexpected(std::format("Planet step at {} s (duration {} s). {}",
                                           prepared.physical.beginSeconds.str(),
                                           prepared.physical.durationSeconds.str(), step.error()));
    }

    const auto reference = simulation::planetColumns::computeSurfaceReference(step->columns, &queue);
    auto sharedColumns = std::make_shared<const simulation::planetColumns::PlanetColumns>(std::move(step->columns));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(sharedColumns), prepared.after});
    return publishSnapshot(Snapshot{base.runIdentity, std::move(sample), step->balance, reference, base.version,
                                    base.initialPointCount, base.planetSeed},
                           &base);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRun

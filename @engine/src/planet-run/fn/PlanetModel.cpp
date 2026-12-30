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
#include <memory>
#include <mutex>
#include <optional>
#include <utility>
#include <vector>

namespace derivean::engine::planetRun {
namespace {

// Thread-safe recycled PlanetColumns buffer pool: when the last shared_ptr reader of a retired Snapshot drops its
// reference (guaranteed happens-before by C++ shared_ptr atomic refcount), the custom deleter returns the warm
// PlanetColumns allocation here so PlanetModel::advance reuses all ~465 vector capacities without mmap/munmap churn.
struct RecycledPlanetColumnsPool {
    static constexpr std::size_t maximumRecycledBuffers = 2U;
    std::mutex mutex;
    std::vector<std::unique_ptr<simulation::planetColumns::PlanetColumns>> availableBuffers;

    [[nodiscard]] std::unique_ptr<simulation::planetColumns::PlanetColumns> acquire(std::uint32_t expectedColumnCount) {
        const std::lock_guard lock(mutex);
        while (!availableBuffers.empty()) {
            auto candidate = std::move(availableBuffers.back());
            availableBuffers.pop_back();
            if (candidate && candidate->columnCount() == expectedColumnCount) {
                return candidate;
            }
        }
        return std::make_unique<simulation::planetColumns::PlanetColumns>();
    }

    void release(std::unique_ptr<simulation::planetColumns::PlanetColumns> retired) noexcept {
        if (!retired) {
            return;
        }
        try {
            const std::lock_guard lock(mutex);
            if (availableBuffers.size() < maximumRecycledBuffers) {
                availableBuffers.push_back(std::move(retired));
            }
        } catch (...) {
            // Destroy outside pool if mutex acquisition ever throws.
            retired.reset();
        }
    }
};

[[nodiscard]] std::shared_ptr<RecycledPlanetColumnsPool>& acquireRecycledPlanetColumnsPool() {
    static auto pool = std::make_shared<RecycledPlanetColumnsPool>();
    return pool;
}

[[nodiscard]] std::shared_ptr<const simulation::planetColumns::PlanetColumns> wrapRecycledImmutableColumns(
    std::unique_ptr<simulation::planetColumns::PlanetColumns> columns) {
    auto pool = acquireRecycledPlanetColumnsPool();
    simulation::planetColumns::PlanetColumns* rawPointer = columns.release();
    return std::shared_ptr<const simulation::planetColumns::PlanetColumns>(
        rawPointer, [weakPool = std::weak_ptr<RecycledPlanetColumnsPool>(pool)](
                        const simulation::planetColumns::PlanetColumns* retired) noexcept {
            auto mutableRetired = std::unique_ptr<simulation::planetColumns::PlanetColumns>(
                const_cast<simulation::planetColumns::PlanetColumns*>(retired));
            if (auto lockedPool = weakPool.lock()) {
                lockedPool->release(std::move(mutableRetired));
            }
        });
}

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
    auto& pool = acquireRecycledPlanetColumnsPool();
    auto recycledColumns = pool->acquire(base.sample->columns->columnCount());
    simulation::planetEvolution::PlanetStepResult step{};
    step.columns = std::move(*recycledColumns);
    if (auto advanced = simulation::planetEvolution::advancePlanetColumnsInto(*base.sample->columns, prepared.physical,
                                                                              step, inputs);
        !advanced) {
        *recycledColumns = std::move(step.columns);
        pool->release(std::move(recycledColumns));
        return std::unexpected(std::format("Planet step at {} s (duration {} s). {}",
                                           prepared.physical.beginSeconds.str(),
                                           prepared.physical.durationSeconds.str(), advanced.error()));
    }

    const auto reference = simulation::planetColumns::computeSurfaceReference(step.columns, &queue);
    *recycledColumns = std::move(step.columns);
    auto sharedColumns = wrapRecycledImmutableColumns(std::move(recycledColumns));
    auto sample = std::make_shared<const PlanetSample>(PlanetSample{std::move(sharedColumns), prepared.after});
    return publishSnapshot(Snapshot{base.runIdentity, std::move(sample), step.balance, reference, base.version,
                                    base.initialPointCount, base.planetSeed},
                           &base);
} catch (const std::exception& failure) {
    return std::unexpected(failure.what());
}

} // namespace derivean::engine::planetRun

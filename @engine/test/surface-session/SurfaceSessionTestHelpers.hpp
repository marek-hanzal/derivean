#pragma once

#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planet-run/service/RunController.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::engine::test::detail {

struct MockBoundaryController {
    planetRun::RunStatus<planetRun::Snapshot> status{};
    bool boundaryActive = false;
    std::size_t commitCallCount = 0U;
    std::size_t pauseCallCount = 0U;
    std::size_t enterDayTimeCallCount = 0U;
    std::size_t advanceDayTimeCallCount = 0U;
    std::int64_t lastAdvanceDayTimeSeconds = 0;

    [[nodiscard]] planetRun::RunStatus<planetRun::Snapshot> read() const {
        return status;
    }

    [[nodiscard]] bool isBoundaryCandidateActive() const noexcept {
        return boundaryActive;
    }

    [[nodiscard]] planetRun::LiveHistoryCommitGuard tryAcquireLiveHistoryCommitGuard() noexcept {
        if (boundaryActive) {
            return {};
        }
        return planetRun::LiveHistoryCommitGuard{this, &noopReleaseCallback};
    }

    static void noopReleaseCallback(void* /*owner*/) noexcept {
    }

    [[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveEventsBatch(
        std::uint64_t /*expectedRunIdentity*/, const simulation::history::CausalEventBatch& eventBatch) {
        ++commitCallCount;
        if (boundaryActive) {
            return std::unexpected(
                "Cannot commit live history event batch while a planetary boundary candidate is active");
        }
        simulation::history::CommittedEventBatchResult result{};
        result.publishSequence = 1U;
        result.assignedEventIdentifiers.reserve(eventBatch.entries.size());
        for (std::size_t index = 0U; index < eventBatch.entries.size(); ++index) {
            result.assignedEventIdentifiers.push_back(100U + index);
        }
        return result;
    }

    [[nodiscard]] planetRun::CommandResult pause() {
        ++pauseCallCount;
        if (status.phase == planetRun::Phase::running) {
            status.phase = planetRun::Phase::pauseRequested;
        }
        return {};
    }

    [[nodiscard]] planetRun::CommandResult enterDayTime() {
        ++enterDayTimeCallCount;
        status.phase = planetRun::Phase::running;
        return {};
    }

    [[nodiscard]] planetRun::CommandResult advanceDayTime(simulation::time::ExactSeconds durationSeconds) {
        ++advanceDayTimeCallCount;
        lastAdvanceDayTimeSeconds = durationSeconds.wholeSeconds;
        status.phase = planetRun::Phase::running;
        return {};
    }
};

} // namespace derivean::engine::test::detail

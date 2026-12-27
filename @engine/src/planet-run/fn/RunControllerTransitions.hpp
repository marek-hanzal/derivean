#pragma once

#include "history/schema/CausalEventBatch.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include "planet-run/schema/RunControllerControlState.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "planet-run/schema/StepInput.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <stop_token>
#include <string>

namespace derivean::engine::planetRun::detail {

[[nodiscard]] std::size_t computeDeepTimeWorkerThreadCount() noexcept;

[[nodiscard]] core::threading::ThreadQualityOfService selectDeepTimeWorkerQualityOfService() noexcept;

[[nodiscard]] bool isWorkerWakeablePhase(bool closing, Phase phase, std::size_t activeLiveCommitGuards = 0U) noexcept;

[[nodiscard]] bool isBoundaryCandidateActiveLocked(const RunControllerControlState& controlState,
                                                   Phase currentPhase) noexcept;

void swapRunControllerControlState(RunControllerControlState& controlState, std::stop_source& replacementCancellation,
                                   std::shared_ptr<PlanetRunHistory>& replacementHistory) noexcept;

[[nodiscard]] std::expected<std::uint64_t, std::string> validateDeepTimeJumpTarget(
    const StepInput& steps, const simulation::time::SampleTime* currentSampleTime);

[[nodiscard]] std::expected<Phase, std::string> resolvePauseTargetPhase(const RunControllerControlState& controlState,
                                                                        Phase currentPhase, bool hasSnapshot);

[[nodiscard]] CommandResult validateResumeRunRequest(Phase currentPhase,
                                                     const simulation::time::SampleTime* currentSampleTime,
                                                     std::uint64_t targetStep);

[[nodiscard]] CommandResult validateAdvanceDayTimeRequest(Phase currentPhase,
                                                          const simulation::time::SampleTime* currentSampleTime,
                                                          simulation::time::ExactSeconds durationSeconds);

[[nodiscard]] CommandResult validateTimeModeTransitionRequest(Phase currentPhase,
                                                              const simulation::time::SampleTime* currentSampleTime,
                                                              simulation::time::TimeMode targetMode);

[[nodiscard]] CommandResult validateTargetStepRequest(Phase currentPhase,
                                                      const simulation::time::SampleTime* currentSampleTime,
                                                      std::uint64_t targetStep, std::uint64_t configuredStepCount);

void commitBoundaryFailureLocked(RunControllerControlState& controlState, Phase& phaseOut, std::string& errorOut,
                                 const std::shared_ptr<PlanetRunHistory>& runHistory, std::string failureMessage);

void commitBoundarySuccessLocked(RunControllerControlState& controlState, Phase& phaseInOut,
                                 std::uint64_t& targetStepInOut, HistoryView& historyOut,
                                 const std::shared_ptr<PlanetRunHistory>& runHistory, std::uint64_t nextPublishSequence,
                                 std::uint64_t committedStep, bool hadTransition, bool hadDayDuration) noexcept;

[[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitLiveEventsBatchLocked(
    RunControllerControlState& controlState, Phase currentPhase, std::uint64_t currentRunIdentity,
    HistoryView& historyOut, std::uint64_t expectedRunIdentity,
    const simulation::history::CausalEventBatch& eventBatch);

} // namespace derivean::engine::planetRun::detail

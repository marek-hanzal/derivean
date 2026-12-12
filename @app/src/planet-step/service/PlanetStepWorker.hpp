#pragma once

#include "planet-step/schema/PlanetStepRequest.hpp"
#include "planet-step/schema/PlanetStepResult.hpp"
#include "planet/schema/StepProgress.hpp"

#include <condition_variable>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::application {

class PlanetStepWorker {
  public:
    PlanetStepWorker();
    ~PlanetStepWorker();
    void request(PlanetStepRequest request);
    void finishAdmittedOnly();
    void discardPending();
    [[nodiscard]] std::optional<double> pendingStepProgressFraction() const noexcept;
    [[nodiscard]] std::optional<std::vector<PlanetStepResult>> takeReady();

  private:
    void run(std::stop_token stop);
    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::shared_ptr<simulation::planet::StepProgress> progress_;
    bool finishAdmittedOnly_ = false;
    std::optional<PlanetStepRequest> pending_;
    std::optional<std::vector<PlanetStepResult>> ready_;
    std::jthread worker_;
};

} // namespace derivean::application

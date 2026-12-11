#pragma once

#include "planet-step/schema/PlanetStepRequest.hpp"
#include "planet-step/schema/PlanetStepResult.hpp"

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::application {

class PlanetStepWorker {
  public:
    PlanetStepWorker();
    void request(PlanetStepRequest request);
    void discardPending();
    [[nodiscard]] std::optional<PlanetStepResult> takeReady();

  private:
    void run(std::stop_token stop);
    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::uint64_t revision_ = 0;
    std::optional<PlanetStepRequest> pending_;
    std::optional<PlanetStepResult> ready_;
    std::jthread worker_;
};

} // namespace derivean::application

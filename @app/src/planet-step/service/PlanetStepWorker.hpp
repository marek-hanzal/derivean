#pragma once

#include "planet-step/schema/PlanetStepRequest.hpp"
#include "planet-step/schema/PlanetStepResult.hpp"

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

namespace derivean::application {

class PlanetStepWorker {
  public:
    PlanetStepWorker();
    void request(PlanetStepRequest request);
    void finishAdmittedOnly();
    void discardPending();
    [[nodiscard]] std::optional<std::vector<PlanetStepResult>> takeReady();

  private:
    void run(std::stop_token stop);
    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::uint64_t revision_ = 0;
    bool finishAdmittedOnly_ = false;
    std::optional<PlanetStepRequest> pending_;
    std::optional<std::vector<PlanetStepResult>> ready_;
    std::jthread worker_;
};

} // namespace derivean::application

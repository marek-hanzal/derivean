#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingSnapshot.hpp"

#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::application {

class SurfaceCoolingWorker {
  public:
    SurfaceCoolingWorker();
    ~SurfaceCoolingWorker();
    void request(SurfaceCoolingRequest request);
    void discardPending();
    [[nodiscard]] std::optional<SurfaceCoolingSnapshot> takeReady();

  private:
    void run(std::stop_token stop);

    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::stop_source activeRequest_;
    bool resetSession_ = false;
    std::uint64_t revision_ = 0;
    std::optional<SurfaceCoolingRequest> pendingRequest_;
    std::optional<SurfaceCoolingSnapshot> ready_;
    std::jthread worker_;
};

} // namespace derivean::application

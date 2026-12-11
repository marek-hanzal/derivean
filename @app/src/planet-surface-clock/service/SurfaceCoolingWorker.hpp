#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingSnapshot.hpp"

#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::application {

struct SurfaceCoolingSession;

class SurfaceCoolingWorker {
  public:
    SurfaceCoolingWorker();
    ~SurfaceCoolingWorker();
    void request(SurfaceCoolingRequest request);
    void confirmPending() noexcept;
    void discardPending();
    [[nodiscard]] std::optional<SurfaceCoolingSnapshot> takeReady();

  private:
    void run(std::stop_token stop);

    std::mutex mutex_;
    std::condition_variable_any wake_;
    std::stop_source activeRequest_;
    // A worker wake can only advance the private history. Publication
    // promotes the checkpoint under the same lock as request replacement.
    std::shared_ptr<const SurfaceCoolingSession> confirmedSession_;
    std::shared_ptr<const SurfaceCoolingSession> pendingSession_;
    std::uint64_t revision_ = 0;
    std::optional<SurfaceCoolingRequest> pendingRequest_;
    std::optional<SurfaceCoolingSnapshot> ready_;
    std::jthread worker_;
};

} // namespace derivean::application

#pragma once

#include "planet-surface-input/schema/PlayerMotionStep.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <memory>
#include <semaphore>
#include <thread>

namespace derivean::application {

// One producer and one worker. Only the producer changes the owning pointer.
// The semaphores hand over exclusive access to its contents.
class PlayerMotionWorker {
  public:
    PlayerMotionWorker();
    ~PlayerMotionWorker();

    [[nodiscard]] bool pending() const noexcept {
        return step_ != nullptr;
    }

    void request(PlayerMotionStep step);
    [[nodiscard]] std::unique_ptr<PlayerMotionStep> takeReady();

  private:
    void run(std::stop_token stop);
    engine::surfaceExplorer::SurfacePlayerCollision collision_;
    std::unique_ptr<PlayerMotionStep> step_;
    std::counting_semaphore<2> requested_{0};
    std::binary_semaphore completed_{0};
    std::jthread worker_;
};

} // namespace derivean::application

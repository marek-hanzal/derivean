#pragma once

#include "frame-arena/schema/FrameArenaCheckpoint.hpp"
#include "frame-arena/service/LinearBumpArena.hpp"

namespace derivean::engine::frameArena {

// RAII scope guard that captures a LinearBumpArena offset on entry and rewinds to it in O(1) on scope exit.
class ScopedFrameArenaCheckpoint final {
  public:
    explicit ScopedFrameArenaCheckpoint(LinearBumpArena& arena) noexcept
        : arena_(&arena), checkpoint_(arena.captureCheckpoint()) {
    }

    ~ScopedFrameArenaCheckpoint() noexcept {
        if (arena_ != nullptr) {
            static_cast<void>(arena_->rewindToCheckpoint(checkpoint_));
        }
    }

    ScopedFrameArenaCheckpoint(const ScopedFrameArenaCheckpoint&) = delete;
    ScopedFrameArenaCheckpoint& operator=(const ScopedFrameArenaCheckpoint&) = delete;
    ScopedFrameArenaCheckpoint(ScopedFrameArenaCheckpoint&&) = delete;
    ScopedFrameArenaCheckpoint& operator=(ScopedFrameArenaCheckpoint&&) = delete;

    [[nodiscard]] const FrameArenaCheckpoint& checkpoint() const noexcept {
        return checkpoint_;
    }

  private:
    LinearBumpArena* arena_ = nullptr;
    FrameArenaCheckpoint checkpoint_{};
};

} // namespace derivean::engine::frameArena

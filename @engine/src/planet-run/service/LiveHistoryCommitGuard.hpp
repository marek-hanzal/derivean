#pragma once

#include <utility>

namespace derivean::engine::planetRun {

// Non-blocking scoped RAII exclusion guard acquired from RunController before mutating live Day-Time hazard ledgers
// and committing mandatory causal history batches. While any guard is active, the RunController worker stays parked
// and cannot open a competing planetary boundary candidate, eliminating the check-then-commit TOCTOU race.
class LiveHistoryCommitGuard final {
  public:
    LiveHistoryCommitGuard() noexcept = default;

    LiveHistoryCommitGuard(void* owner, void (*releaseCallback)(void*) noexcept) noexcept
        : owner_(owner), releaseCallback_(releaseCallback) {
    }

    ~LiveHistoryCommitGuard() {
        reset();
    }

    LiveHistoryCommitGuard(const LiveHistoryCommitGuard&) = delete;
    LiveHistoryCommitGuard& operator=(const LiveHistoryCommitGuard&) = delete;

    LiveHistoryCommitGuard(LiveHistoryCommitGuard&& other) noexcept
        : owner_(std::exchange(other.owner_, nullptr)),
          releaseCallback_(std::exchange(other.releaseCallback_, nullptr)) {
    }

    LiveHistoryCommitGuard& operator=(LiveHistoryCommitGuard&& other) noexcept {
        if (this != &other) {
            reset();
            owner_ = std::exchange(other.owner_, nullptr);
            releaseCallback_ = std::exchange(other.releaseCallback_, nullptr);
        }
        return *this;
    }

    [[nodiscard]] explicit operator bool() const noexcept {
        return owner_ != nullptr;
    }

    void reset() noexcept {
        if (owner_ != nullptr && releaseCallback_ != nullptr) {
            releaseCallback_(owner_);
        }
        owner_ = nullptr;
        releaseCallback_ = nullptr;
    }

  private:
    void* owner_ = nullptr;
    void (*releaseCallback_)(void*) noexcept = nullptr;
};

} // namespace derivean::engine::planetRun

#pragma once
#include "calculation-execution/schema/CommittedSample.hpp"
#include <mutex>
#include <utility>

namespace derivean::engine::execution {
// A fresh lease supersedes every older attempt, even after reloading the same revision.
// Retain the immutable snapshot outside the critical section, including during validation.
template <typename Time, typename Continuation> class SampleStore {
  public:
    using Sample = CommittedSample<Time, Continuation>;
    using View = std::shared_ptr<const Sample>;
    using Lease = std::shared_ptr<const View>;

    // A missing view has neither an inventory nor a clock. A lease can still identify this empty base.
    SampleStore() = default;

    explicit SampleStore(Sample sample) : current(std::make_shared<const Sample>(std::move(sample))) {
    }

    [[nodiscard]] View read() const {
        const std::lock_guard lock(mutex);
        return current;
    }

    void replace(Sample sample) {
        auto replacement = std::make_shared<const Sample>(std::move(sample));
        const std::lock_guard lock(mutex);
        active.reset();
        current.swap(replacement);
    }

    [[nodiscard]] Lease begin(const View& expected) {
        const std::lock_guard lock(mutex);
        if (expected != current) {
            return {};
        }
        auto lease = std::make_shared<const View>(current);
        active = lease;
        return lease;
    }

    [[nodiscard]] bool isActive(const Lease& lease) const {
        const std::lock_guard lock(mutex);
        return lease && active.lock() == lease;
    }

    [[nodiscard]] View publish(const Lease& lease, Sample sample) {
        auto replacement = std::make_shared<const Sample>(std::move(sample));
        const std::lock_guard lock(mutex);
        if (!lease || active.lock() != lease) {
            return {};
        }
        active.reset();
        current.swap(replacement);
        return current;
    }

  private:
    mutable std::mutex mutex;
    View current;
    std::weak_ptr<const View> active;
};
} // namespace derivean::engine::execution

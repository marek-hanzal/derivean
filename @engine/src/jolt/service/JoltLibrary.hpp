#pragma once

// Jolt sets its configuration macros before any of the component headers.
#include <Jolt/Jolt.h>

#include <Jolt/Core/Factory.h>
#include <Jolt/RegisterTypes.h>
#include <memory>
#include <mutex>

namespace derivean::engine::jolt {

class JoltLibrary {
  public:
    JoltLibrary() {
        JPH::RegisterDefaultAllocator();
        JPH::Factory::sInstance = &factory_;
        JPH::RegisterTypes();
    }

    ~JoltLibrary() {
        JPH::UnregisterTypes();
        JPH::Factory::sInstance = nullptr;
    }

    JoltLibrary(const JoltLibrary&) = delete;
    JoltLibrary& operator=(const JoltLibrary&) = delete;
    JoltLibrary(JoltLibrary&&) = delete;
    JoltLibrary& operator=(JoltLibrary&&) = delete;

  private:
    JPH::Factory factory_;
};

// Reference-counted handle sharing a single process-wide Jolt factory while at least one owner is alive.
[[nodiscard]] inline std::shared_ptr<JoltLibrary> acquireSharedJoltLibrary() {
    static std::mutex mutex;
    static std::weak_ptr<JoltLibrary> active;
    const std::scoped_lock lock(mutex);
    if (auto existing = active.lock()) {
        return existing;
    }
    auto created = std::make_shared<JoltLibrary>();
    active = created;
    return created;
}

} // namespace derivean::engine::jolt

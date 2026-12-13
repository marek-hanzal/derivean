#pragma once

// Jolt sets its configuration macros before any of the component headers.
#include <Jolt/Jolt.h>

#include <Jolt/Core/Factory.h>
#include <Jolt/RegisterTypes.h>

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

} // namespace derivean::engine::jolt

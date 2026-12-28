#include "jolt/JoltLifecycleTests.hpp"

#include "jolt/service/JoltLibrary.hpp"

#include <Jolt/Core/Factory.h>
#include <Jolt/Jolt.h>

namespace derivean::engine::test {

bool checkJoltLifecycle() {
    {
        derivean::engine::jolt::JoltLibrary library;
        if (JPH::Factory::sInstance == nullptr || JPH::Factory::sInstance->GetAllClasses().empty()) {
            return false;
        }
    }
    return JPH::Factory::sInstance == nullptr;
}

} // namespace derivean::engine::test

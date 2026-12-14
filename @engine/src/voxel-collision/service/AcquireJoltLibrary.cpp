#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "jolt/service/JoltLibrary.hpp"

#include <condition_variable>
#include <mutex>
#include <optional>

namespace derivean::engine::voxelCollision {
namespace {

struct Registration;

struct RegistrationOwner {
    std::mutex mutex;
    std::condition_variable released;
    std::weak_ptr<Registration> registration;
    bool libraryAlive = false;
};

struct Registration {
    explicit Registration(RegistrationOwner& owner) : owner(owner) {
    }

    ~Registration() {
        {
            std::lock_guard lock(owner.mutex);
            library.reset();
            owner.libraryAlive = false;
        }
        owner.released.notify_all();
    }

    RegistrationOwner& owner;
    std::optional<jolt::JoltLibrary> library{std::in_place};
};

} // namespace

std::shared_ptr<const jolt::JoltLibrary> acquireJoltLibrary() {
    static RegistrationOwner owner;
    std::unique_lock lock(owner.mutex);
    // Expiration can precede teardown while the retiring registration waits on this lock.
    auto registration = owner.registration.lock();
    while (!registration && owner.libraryAlive) {
        owner.released.wait(lock);
        registration = owner.registration.lock();
    }
    if (!registration) {
        registration = std::make_shared<Registration>(owner);
        owner.registration = registration;
        owner.libraryAlive = true;
    }
    const auto* library = &*registration->library;
    return {std::move(registration), library};
}

} // namespace derivean::engine::voxelCollision

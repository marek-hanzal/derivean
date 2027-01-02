#pragma once

#include "jolt/schema/JoltBodyHandle.hpp"
#include "jolt/schema/JoltBodyPoolEntry.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/EActivation.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cstddef>
#include <span>

namespace derivean::engine::jolt {

// Contiguous generational handle pool managing JPH::BodyID lifetimes inside a JPH::PhysicsSystem:
// O(1) generation-checked body lookup, immunity to stale-body reuse, and linear teardown over contiguous memory.
class JoltBodyPool final {
  public:
    JoltBodyPool() = default;

    JoltBodyPool(const JoltBodyPool&) = delete;
    JoltBodyPool& operator=(const JoltBodyPool&) = delete;
    JoltBodyPool(JoltBodyPool&&) = delete;
    JoltBodyPool& operator=(JoltBodyPool&&) = delete;

    void reserve(std::size_t requestedCapacity) {
        bodySlots_.reserve(requestedCapacity);
    }

    [[nodiscard]] JoltBodyHandle createAndAddBody(JPH::PhysicsSystem& physicsSystem,
                                                  const JPH::BodyCreationSettings& creationSettings,
                                                  JPH::EActivation activation) {
        const JPH::BodyID createdBodyIdentifier =
            physicsSystem.GetBodyInterface().CreateAndAddBody(creationSettings, activation);
        if (createdBodyIdentifier.IsInvalid()) {
            return JoltBodyHandle{};
        }
        try {
            return bodySlots_.emplace(JoltBodyPoolEntry{.bodyIdentifier = createdBodyIdentifier});
        } catch (...) {
            auto& bodyInterface = physicsSystem.GetBodyInterface();
            bodyInterface.RemoveBody(createdBodyIdentifier);
            bodyInterface.DestroyBody(createdBodyIdentifier);
            throw;
        }
    }

    [[nodiscard]] bool contains(JoltBodyHandle handle) const noexcept {
        return bodySlots_.contains(handle);
    }

    [[nodiscard]] JPH::BodyID findBodyIdentifier(JoltBodyHandle handle) const noexcept {
        const JoltBodyPoolEntry* entry = bodySlots_.find(handle);
        return entry != nullptr ? entry->bodyIdentifier : JPH::BodyID{};
    }

    bool setPositionAndRotation(JPH::PhysicsSystem& physicsSystem, JoltBodyHandle handle, const JPH::RVec3& position,
                                const JPH::Quat& rotation, JPH::EActivation activation) const noexcept {
        const JoltBodyPoolEntry* entry = bodySlots_.find(handle);
        if (entry == nullptr || entry->bodyIdentifier.IsInvalid()) {
            return false;
        }
        physicsSystem.GetBodyInterface().SetPositionAndRotation(entry->bodyIdentifier, position, rotation, activation);
        return true;
    }

    bool destroyBody(JPH::PhysicsSystem& physicsSystem, JoltBodyHandle handle) noexcept {
        const JoltBodyPoolEntry* entry = bodySlots_.find(handle);
        if (entry == nullptr) {
            return false;
        }
        const JPH::BodyID bodyIdentifier = entry->bodyIdentifier;
        if (!bodyIdentifier.IsInvalid()) {
            auto& bodyInterface = physicsSystem.GetBodyInterface();
            bodyInterface.RemoveBody(bodyIdentifier);
            bodyInterface.DestroyBody(bodyIdentifier);
        }
        return bodySlots_.erase(handle);
    }

    void destroyAllBodies(JPH::PhysicsSystem& physicsSystem) noexcept {
        auto& bodyInterface = physicsSystem.GetBodyInterface();
        for (const JoltBodyPoolEntry& entry : bodySlots_.values()) {
            if (!entry.bodyIdentifier.IsInvalid()) {
                bodyInterface.RemoveBody(entry.bodyIdentifier);
                bodyInterface.DestroyBody(entry.bodyIdentifier);
            }
        }
        bodySlots_.clear();
    }

    [[nodiscard]] std::size_t activeBodyCount() const noexcept {
        return bodySlots_.size();
    }

    [[nodiscard]] std::span<const JoltBodyPoolEntry> entries() const noexcept {
        return bodySlots_.values();
    }

  private:
    slotMap::SlotMap<JoltBodyPoolEntry, JoltBodyHandleTag> bodySlots_{};
};

} // namespace derivean::engine::jolt

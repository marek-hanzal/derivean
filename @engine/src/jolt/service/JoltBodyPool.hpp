#pragma once

#include "jolt/schema/JoltBodyHandle.hpp"
#include "jolt/schema/JoltBodyPoolColdMetadata.hpp"
#include "jolt/schema/JoltBodyPoolHotEntry.hpp"
#include "slot-map/schema/SplitHotColdSlotMap.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/EActivation.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::jolt {

// Contiguous generational hot/cold split handle pool managing JPH::BodyID lifetimes inside a JPH::PhysicsSystem:
// O(1) generation-checked body lookup, immunity to stale-body reuse, <= 16-byte hot array for linear per-frame scans
// and teardown, and a parallel cold array for shape/creation/inspector metadata indexed by the exact same handle.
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
                                                  JPH::EActivation activation,
                                                  stringIdentifier::StringIdentifier diagnosticTag = {}) {
        const JPH::BodyID createdBodyIdentifier =
            physicsSystem.GetBodyInterface().CreateAndAddBody(creationSettings, activation);
        if (createdBodyIdentifier.IsInvalid()) {
            return JoltBodyHandle{};
        }
        try {
            const JoltBodyPoolHotEntry hotEntry{
                .bodyIdentifier = createdBodyIdentifier,
                .objectLayer = creationSettings.mObjectLayer,
                .motionType = static_cast<std::uint8_t>(creationSettings.mMotionType),
                .active = (activation == JPH::EActivation::Activate) &&
                          (creationSettings.mMotionType != JPH::EMotionType::Static),
            };
            const JoltBodyPoolColdMetadata coldMetadata{
                .initialPositionMeters = creationSettings.mPosition,
                .initialRotation = creationSettings.mRotation,
                .shape = creationSettings.GetShape(),
                .creationSequence = ++nextCreationSequence_,
                .diagnosticTag = diagnosticTag,
                .motionQuality = creationSettings.mMotionQuality,
                .isSensor = creationSettings.mIsSensor,
            };
            return bodySlots_.emplace(hotEntry, coldMetadata);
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
        const JoltBodyPoolHotEntry* entry = bodySlots_.findHot(handle);
        return entry != nullptr ? entry->bodyIdentifier : JPH::BodyID{};
    }

    [[nodiscard]] const JoltBodyPoolHotEntry* findHotEntry(JoltBodyHandle handle) const noexcept {
        return bodySlots_.findHot(handle);
    }

    [[nodiscard]] const JoltBodyPoolColdMetadata* findColdMetadata(JoltBodyHandle handle) const noexcept {
        return bodySlots_.findCold(handle);
    }

    bool setPositionAndRotation(JPH::PhysicsSystem& physicsSystem, JoltBodyHandle handle, const JPH::RVec3& position,
                                const JPH::Quat& rotation, JPH::EActivation activation) noexcept {
        JoltBodyPoolHotEntry* entry = bodySlots_.findHot(handle);
        if (entry == nullptr || entry->bodyIdentifier.IsInvalid()) {
            return false;
        }
        physicsSystem.GetBodyInterface().SetPositionAndRotation(entry->bodyIdentifier, position, rotation, activation);
        if (activation == JPH::EActivation::Activate &&
            entry->motionType != static_cast<std::uint8_t>(JPH::EMotionType::Static)) {
            entry->active = true;
        }
        return true;
    }

    bool destroyBody(JPH::PhysicsSystem& physicsSystem, JoltBodyHandle handle) noexcept {
        const JoltBodyPoolHotEntry* entry = bodySlots_.findHot(handle);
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
        for (const JoltBodyPoolHotEntry& entry : bodySlots_.hotSpan()) {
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

    [[nodiscard]] std::span<const JoltBodyPoolHotEntry> entries() const noexcept {
        return bodySlots_.hotSpan();
    }

    [[nodiscard]] std::span<const JoltBodyPoolHotEntry> hotEntries() const noexcept {
        return bodySlots_.hotSpan();
    }

    [[nodiscard]] std::span<const JoltBodyPoolColdMetadata> coldMetadataEntries() const noexcept {
        return bodySlots_.coldSpan();
    }

  private:
    slotMap::SplitHotColdSlotMap<JoltBodyPoolHotEntry, JoltBodyPoolColdMetadata, JoltBodyHandleTag> bodySlots_{};
    std::uint64_t nextCreationSequence_ = 0U;
};

} // namespace derivean::engine::jolt

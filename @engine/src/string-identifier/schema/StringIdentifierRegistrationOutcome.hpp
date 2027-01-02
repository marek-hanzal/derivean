#pragma once

#include <cstdint>

namespace derivean::engine::stringIdentifier {

enum class StringIdentifierRegistrationOutcome : std::uint8_t {
    EmptyIgnored = 0U,
    Inserted = 1U,
    AlreadyRegistered = 2U,
    CollisionDetected = 3U,
};

} // namespace derivean::engine::stringIdentifier

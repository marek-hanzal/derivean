#pragma once

#include <cstdint>

namespace derivean::core::graph {

// Specialization point for domain quantity systems.
template <typename QuantityType> struct QuantityTraits;

template <typename QuantityType, typename Shape> struct DefaultQuantityTraits {
    using ShapeType = Shape;

    static consteval bool isStockQuantity(QuantityType) noexcept {
        return false;
    }

    static consteval bool isTransferShape(ShapeType) noexcept {
        return false;
    }

    static consteval bool isSettlementQuantity(QuantityType) noexcept {
        return false;
    }

    static consteval bool supportsSettlement(QuantityType) noexcept {
        return false;
    }

    static consteval bool requiresTransferShapeForProposal(QuantityType) noexcept {
        return false;
    }

    static consteval bool isUnboundCoordinate(QuantityType) noexcept {
        return false;
    }

    static consteval bool requiresInterval(QuantityType, QuantityType) noexcept {
        return false;
    }

    static consteval bool isWakeQuantity(QuantityType) noexcept {
        return false;
    }
};

// Placeholder quantity type for empty or fieldless graph diagnostics.
enum class NoQuantity : std::uint8_t { none = 0 };

template <> struct QuantityTraits<NoQuantity> : DefaultQuantityTraits<NoQuantity, NoQuantity> {};

} // namespace derivean::core::graph

#pragma once
#include "world-flux/fn/Proportion.hpp"
#include "world-frame/fn/Transform.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-transfer/schema/Parcel.hpp"

namespace derivean::world::transfer {

inline bool sameSite(const MetricCube& first, const MetricCube& second) {
    if (first.edgeMeters != second.edgeMeters ||
        computeVectorLengthSquared(subtractVectors(first.centerMeters, second.centerMeters)) != 0.) {
        return false;
    }
    for (unsigned index = 0; index < 3; ++index) {
        if (computeVectorLength(subtractVectors(first.axes[index], second.axes[index])) >
            32. * std::numeric_limits<double>::epsilon()) {
            return false;
        }
    }
    return true;
}

inline bool overlaps(const MetricCube& first, const MetricCube& second) {
    const auto offset = subtractVectors(first.centerMeters, second.centerMeters);
    const auto separated = [&](Vector3Double axis) {
        if (computeVectorLengthSquared(axis) == 0.) {
            return false;
        }
        const auto radius = [&](const MetricCube& box) {
            double sum = 0.;
            for (auto direction : box.axes) {
                sum += std::abs(computeDotProduct(direction, axis));
            }
            return sum * box.edgeMeters * .5;
        };
        return std::abs(computeDotProduct(axis, offset)) >= radius(first) + radius(second);
    };
    for (auto axis : first.axes) {
        if (separated(axis)) {
            return false;
        }
        for (auto other : second.axes) {
            if (separated(other) || separated(computeCrossProduct(axis, other))) {
                return false;
            }
        }
    }
    return true;
}

// Rounding determines one mass in local units. All other channels use the
// very same rational share. No projection of a remaining stock is written back.
inline MaterialBalance apportion(const MaterialBalance& stock, QuantityCount mass) {
    MaterialBalance amount{mass, flux::proportion(stock.internalEnergy, mass, stock.mass)};
    for (unsigned axis = 0; axis < 3; ++axis) {
        amount.momentum[axis] = flux::proportion(stock.momentum[axis], mass, stock.mass);
    }
    return amount;
}

inline void subtract(MaterialBalance& stock, const MaterialBalance& amount) {
    stock.mass -= amount.mass;
    stock.internalEnergy -= amount.internalEnergy;
    for (unsigned axis = 0; axis < 3; ++axis) {
        stock.momentum[axis] -= amount.momentum[axis];
    }
}

std::optional<Parcel> select(const MaterialInventory& inventory, const MaterialMove& move);
bool withdraw(MaterialInventory& candidate, Parcel& parcel);
bool deposit(MaterialInventory& candidate, Parcel& parcel);
bool prepareMotion(const MaterialInventory& inventory, Parcel& parcel);
bool deliverPart(MaterialInventory& candidate, Parcel& parcel);
} // namespace derivean::world::transfer

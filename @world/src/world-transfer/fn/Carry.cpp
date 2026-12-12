#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-transfer/fn/Parcel.hpp"

namespace derivean::world::transfer {
namespace {

// Invert the active quaternion rotation by selecting the largest of the four
// squared components, keeping the normalization well conditioned at half turns.
std::optional<Quaternion> orientation(const MetricCube& box) {
    const auto& axes = box.axes;
    const auto entry = [&](int row, int column) {
        return projectAxis(axes[column], row + 1);
    };
    const double trace = entry(0, 0) + entry(1, 1) + entry(2, 2);
    const auto difference = [&](int axis) {
        return entry((axis + 2) % 3, (axis + 1) % 3) - entry((axis + 1) % 3, (axis + 2) % 3);
    };
    if (trace > 0.) {
        return unitRotation({1. + trace, {difference(0), difference(1), difference(2)}});
    }
    int major = 0;
    for (int axis = 1; axis < 3; ++axis) {
        if (entry(axis, axis) > entry(major, major)) {
            major = axis;
        }
    }
    const auto component = [&](int axis) {
        return axis == major ? 1. - trace + 2. * entry(axis, axis) : entry(axis, major) + entry(major, axis);
    };
    return unitRotation({difference(major), {component(0), component(1), component(2)}});
}

double spinEnergy(const PartMotion& motion, AngularMomentum momentum) {
    return .5 * computeDotProduct(motion.angularVelocityRadiansPerSecond,
                                  angularMomentumKilogramSquareMetersPerSecond(momentum));
}
} // namespace

bool prepareMotion(const MaterialInventory& inventory, Parcel& parcel) {
    const auto& move = parcel.move;
    const auto part =
        move.sourcePart ? partMotion(inventory.movingParts.at(*move.sourcePart)) : std::optional<PartMotion>{};
    if (move.sourcePart && !part) {
        return false;
    }
    const bool arrest = move.arrestOnAttachment;
    if (arrest && (!part || move.recipientPart)) {
        return false;
    }
    if (part && !move.recipientPart && !arrest && parcel.spin.counts != AngularMomentum{}.counts) {
        return false;
    }

    for (auto& component : parcel.components) {
        auto& balance = component.contribution.portion.balance;
        auto& event = component.receipt;
        const auto momentum = momentumKilogramMetersPerSecond(balance);
        const auto displacement = subtractVectors(event.recipientCenterMeters, event.sourceCenterMeters);
        if (arrest) {
            balance.momentum = {};
            event.impulseKilogramMetersPerSecond =
                scaleVector(part->portionMomentaKilogramMetersPerSecond.at(event.route.source.ordinal), -1.);
        } else if (!part) {
            event.angularImpulseKilogramSquareMetersPerSecond = computeCrossProduct(displacement, momentum);
        }
    }
    if (part) {
        // Spin and centre-of-mass motion are shared. Book them once for the whole
        // part. No internal rotation is added to the translational counts.
        auto& receipt = parcel.components.front().receipt;
        receipt.kineticEnergyChangeJoules = -spinEnergy(*part, parcel.spin);
        if (arrest) {
            receipt.kineticEnergyChangeJoules -=
                .5 * computeVectorLengthSquared(part->momentumKilogramMetersPerSecond) / part->massKilograms;
            receipt.angularImpulseKilogramSquareMetersPerSecond = scaleVector(
                addVectors(angularMomentumKilogramSquareMetersPerSecond(parcel.spin),
                           computeCrossProduct(part->centerOfMassMeters, part->momentumKilogramMetersPerSecond)),
                -1.);
        } else if (move.recipientPart) {
            const auto local = localPosition({move.source.centerMeters, move.source.axes}, part->centerOfMassMeters);
            const auto target = planetPosition({move.recipient.centerMeters, move.recipient.axes}, local);
            receipt.angularImpulseKilogramSquareMetersPerSecond = computeCrossProduct(
                subtractVectors(target, part->centerOfMassMeters), part->momentumKilogramMetersPerSecond);
        } else {
            for (auto& component : parcel.components) {
                auto& event = component.receipt;
                const auto momentum = momentumKilogramMetersPerSecond(event.amount);
                event.angularImpulseKilogramSquareMetersPerSecond = computeCrossProduct(
                    subtractVectors(event.recipientCenterMeters, event.sourceCenterMeters), momentum);
            }
        }
    }
    return true;
}

bool deliverPart(MaterialInventory& inventory, Parcel& parcel) {
    const auto target = *parcel.move.recipientPart;
    const auto& box = parcel.move.recipient;
    const auto rotation = orientation(box);
    if (!rotation) {
        return false;
    }
    MovingPart part{};
    part.orientation = *rotation;
    part.angularMomentum = parcel.spin;
    part.layout.originMeters = box.centerMeters;
    MaterialPatch patch{{}, box.edgeMeters, {}};
    patch.cut = parcel.cut;
    for (auto& component : parcel.components) {
        const auto ordinal = part.portions.size();
        (component.other ? patch.other : patch.fill).ordinals.push_back(ordinal);
        part.portions.push_back(component.contribution);
        auto& event = component.receipt;
        event.route.recipient = {target, ordinal};
        event.recipientIdentifier = component.contribution.portion.identifier;
        inventory.history.push_back(event);
    }
    part.layout.patches.push_back(patch);
    if (!attachPart(inventory, target, std::move(part))) {
        return false;
    }
    const auto motion = partMotion(inventory.movingParts.at(target));
    if (!motion) {
        return false;
    }
    inventory.history[inventory.history.size() - parcel.components.size()].kineticEnergyChangeJoules +=
        spinEnergy(*motion, parcel.spin);
    return true;
}
} // namespace derivean::world::transfer

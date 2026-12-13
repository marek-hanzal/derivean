#include "world-transfer/fn/CarryPulse.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include <algorithm>

namespace derivean::world::transfer {
namespace {

bool capture(Parcel& parcel, VolumeAddress root, FacePulse pulse) {
    if (parcel.move.recipientPart) {
        return false;
    }
    const auto owner = [&](bool other) -> ParcelComponent* {
        for (auto& entry : parcel.components) {
            if (entry.other == other && entry.receipt.route.source.owner == MaterialOwner{root}) {
                return &entry;
            }
        }
        return nullptr;
    };
    auto* first = owner(false);
    auto* second = owner(true);
    if (!first && !second) {
        return false;
    }
    if (first && second) {
        if (!parcel.cut) {
            return false;
        }
        const auto& box = parcel.move.source;
        const auto cut = positionedCut(*parcel.cut, {box.centerMeters, box.axes}, pulse.originMeters);
        std::optional<FacePulse> inside;
        if (!splitPulse(pulse, cut, second->pulses, inside)) {
            return false;
        }
        if (inside) {
            first->pulses.push_back(std::move(*inside));
        }
    } else {
        (first ? first : second)->pulses.push_back(std::move(pulse));
    }
    return true;
}

bool carry(FacePulse& pulse, MaterialTransferEvent& event) {
    const MaterialFrame source{event.source.centerMeters, event.source.axes};
    const MaterialFrame recipient{event.recipient.centerMeters, event.recipient.axes};
    const auto before = momentumKilogramMetersPerSecond({0, 0, pulse.momentum});
    const auto displacement = subtractVectors(recipient.originMeters, source.originMeters);
    if (sameSite({{}, source.axes, 1.}, {{}, recipient.axes, 1.})) {
        pulse.originMeters = addVectors(pulse.originMeters, displacement);
    } else {
        const auto rotate = [&](Vector3Double value) {
            return planetVector(recipient, localVector(source, value));
        };
        pulse.originMeters = planetPosition(recipient, localPosition(source, pulse.originMeters));
        pulse.normal = rotate(pulse.normal);
        for (auto& plane : pulse.planes) {
            plane.normal = rotate(plane.normal);
        }
        for (auto& cut : pulse.cuts) {
            cut.center = rotate(cut.center);
        }
        auto rotated = rotate(before);
        const auto quantize = [](double value) {
            return std::abs(value) <= std::ldexp(.5, -momentumFractionBits) ? 0. : value;
        };
        const auto motion = makeBalance(
            0., 0., {quantize(rotated.coordinateX), quantize(rotated.coordinateY), quantize(rotated.coordinateZ)});
        if (!motion) {
            return false;
        }
        pulse.momentum = motion->momentum;
    }
    // Like a prescribed stock rotation, changing a ray's direction needs an
    // actuator impulse. Translation alone leaves all three counts untouched.
    const auto after = momentumKilogramMetersPerSecond({0, 0, pulse.momentum});
    const auto impulse = subtractVectors(after, before);
    event.impulseKilogramMetersPerSecond = addVectors(event.impulseKilogramMetersPerSecond, impulse);
    event.angularImpulseKilogramSquareMetersPerSecond = addVectors(
        event.angularImpulseKilogramSquareMetersPerSecond,
        addVectors(computeCrossProduct(displacement, before), computeCrossProduct(recipient.originMeters, impulse)));
    return true;
}
} // namespace

bool withdrawPulses(MaterialLayout& layout, VolumeAddress root, Parcel& parcel) {
    for (auto& insert : layout.inserts) {
        std::vector<FacePulse> retained;
        for (auto& pulse : insert.outgoing) {
            std::optional<FacePulse> inside;
            if (!splitPulse(std::move(pulse), parcel.move.source, retained, inside) ||
                (inside && !capture(parcel, root, std::move(*inside)))) {
                return false;
            }
        }
        insert.outgoing = std::move(retained);
    }
    return true;
}

bool depositPulses(MaterialInsert& insert, MaterialTransferEvent& event, std::vector<FacePulse>& pulses,
                   std::optional<double> upperRadiusMeters) {
    std::vector<FacePulse> remainder;
    for (auto& pulse : pulses) {
        std::optional<FacePulse> selected;
        if (upperRadiusMeters) {
            const MetricCube centre{pulse.originMeters, {}, 0.};
            const CarriedCut cut{pulse.originMeters, sphericalCut(centre, *upperRadiusMeters, true).residual, true};
            if (!splitPulse(pulse, cut, remainder, selected)) {
                return false;
            }
            if (!selected) {
                continue;
            }
        } else {
            selected = std::move(pulse);
        }
        if (__builtin_add_overflow(event.acousticKineticEnergy, selected->kineticEnergy,
                                   &event.acousticKineticEnergy)) {
            return false;
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            auto& count = event.acousticMomentum[axis];
            if (__builtin_add_overflow(count, selected->momentum[axis], &count)) {
                return false;
            }
        }
        insert.outgoing.push_back(std::move(*selected));
    }
    pulses = std::move(remainder);
    return true;
}

bool carryPulses(ParcelComponent& component) {
    for (auto& pulse : component.pulses) {
        if (!carry(pulse, component.receipt)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world::transfer

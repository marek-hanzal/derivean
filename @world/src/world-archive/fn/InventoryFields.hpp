#pragma once
#include "world-material/schema/MaterialInventory.hpp"
#include <type_traits>

namespace derivean::world::archive {

// The order here is part of the on-disk contract. Never serialize padding, pointers or allocator state.
template <class Stream, class Value> void inventoryFields(Stream& stream, Value& value) {
    using Type = std::remove_cv_t<Value>;
    if constexpr (std::is_same_v<Type, VolumeAddress>) {
        stream(value.block, value.root, value.offset, value.horizontalLevel, value.depthLevel);
    } else if constexpr (std::is_same_v<Type, MaterialPortion>) {
        stream(value.balance, value.composition, value.originEvent, value.origin, value.identifier, value.entrySide,
               value.throughSide, value.donorRadialIndex, value.entryRadialIndex, value.transportedVolumeCubicMeters);
    } else if constexpr (std::is_same_v<Type, MaterialBalance>) {
        stream(value.mass, value.internalEnergy, value.momentum);
    } else if constexpr (std::is_same_v<Type, MaterialRange>) {
        stream(value.first, value.count, value.state);
    } else if constexpr (std::is_same_v<Type, MaterialBlock>) {
        stream(value.ranges, value.portions, value.palette, value.codes);
    } else if constexpr (std::is_same_v<Type, MaterialIdentity>) {
        stream(value.name, value.version);
    } else if constexpr (std::is_same_v<Type, MaterialDefinition>) {
        stream(value.identity, value.structure);
    } else if constexpr (std::is_same_v<Type, MaterialComposition>) {
        stream(value.massFractions);
    } else if constexpr (std::is_same_v<Type, TransferRoute>) {
        stream(value.source, value.recipient);
    } else if constexpr (std::is_same_v<Type, PortionAddress>) {
        stream(value.owner, value.ordinal);
    } else if constexpr (std::is_same_v<Type, PartIdentity>) {
        stream(value.body, value.part);
    } else if constexpr (std::is_same_v<Type, PartPatchAddress>) {
        stream(value.part, value.patch);
    } else if constexpr (std::is_same_v<Type, MovingPart>) {
        stream(value.portions, value.layout, value.orientation.scalar, value.orientation.vector,
               value.angularMomentum.counts, value.indexedRoots);
    } else if constexpr (std::is_same_v<Type, MaterialContribution>) {
        stream(value.identity, value.portion);
    } else if constexpr (std::is_same_v<Type, Vector3Double>) {
        stream(value.coordinateX, value.coordinateY, value.coordinateZ);
    } else if constexpr (std::is_same_v<Type, MetricCube>) {
        stream(value.centerMeters, value.axes, value.edgeMeters);
    } else if constexpr (std::is_same_v<Type, MaterialLayout>) {
        stream(value.originMeters, value.axes, value.background, value.patches, value.supportCubicMeters,
               value.inserts);
    } else if constexpr (std::is_same_v<Type, MaterialFill>) {
        stream(value.ordinals, value.poreHost);
    } else if constexpr (std::is_same_v<Type, MaterialPatch>) {
        stream(value.centerInFrameMeters, value.edgeMeters, value.fill, value.boundsMeters.lower,
               value.boundsMeters.upper, value.cut, value.other, value.occupiedCubicMeters);
    } else if constexpr (std::is_same_v<Type, MaterialInsert>) {
        stream(value.cube, value.fill, value.cut, value.other, value.outgoing);
    } else if constexpr (std::is_same_v<Type, FacePulse>) {
        stream(value.innerMeters, value.outerMeters, value.soundSpeedMetersPerSecond, value.normalSpeedMetersPerSecond,
               value.pressureChangePascals, value.kineticEnergy, value.momentum, value.originMeters, value.normal,
               value.reachMeters, value.planes, value.cuts);
    } else if constexpr (std::is_same_v<Type, CutPlane>) {
        stream(value.normal, value.distanceMeters);
    } else if constexpr (std::is_same_v<Type, CarriedCut>) {
        stream(value.center, value.residual, value.inside);
    } else if constexpr (std::is_same_v<Type, DirectedFace>) {
        stream(value.source, value.recipient, value.root, value.side, value.lower, value.upper);
    } else if constexpr (std::is_same_v<Type, MaterialTransferEvent>) {
        stream(value.epochSeconds, value.localSeconds, value.sourceIdentifier, value.recipientIdentifier, value.route,
               value.material, value.recipientMaterial, value.recipientComposition, value.origin, value.originEvent,
               value.composition, value.amount, value.source, value.recipient, value.sourceCenterMeters,
               value.recipientCenterMeters, value.gravitationalEnergyChangeJoules, value.kineticEnergyChangeJoules,
               value.externalWorkJoules, value.impulseKilogramMetersPerSecond,
               value.angularImpulseKilogramSquareMetersPerSecond, value.sourceCells, value.recipientCells,
               value.acousticKineticEnergy, value.acousticMomentum);
    } else {
        static_assert(sizeof(Type) == 0, "Provide an explicit checkpoint record");
    }
}

template <class Stream, class Inventory> void inventoryMetadata(Stream& stream, Inventory& inventory) {
    stream(inventory.definitions, inventory.compositions, inventory.events, inventory.nextIdentifier,
           inventory.partition, inventory.layouts, inventory.movingParts, inventory.partIndex, inventory.remainders,
           inventory.faceContinuation.remainders, inventory.faceContinuation.nextOutlet, inventory.history,
           inventory.lastTransferInstant, inventory.surfaceDisplacementsMeters, inventory.basalDisplacementsMeters,
           inventory.massResiduals);
}
} // namespace derivean::world::archive

#pragma once
#include "world-balance/schema/AngularMomentum.hpp"
#include "world-balance/schema/TransferRoute.hpp"
#include "world-material/schema/MaterialIdentity.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <vector>

namespace derivean::world {
// One accepted contribution. Owner ordinals describe the historical snapshot only.
// Identifiers follow the lineage even when a block is repacked.
struct MaterialTransferEvent {
    double epochSeconds{};
    double localSeconds{};
    std::uint64_t sourceIdentifier{};
    std::uint64_t recipientIdentifier{};
    TransferRoute route{};
    MaterialIdentity material{};
    // A contact can transfer energy or momentum between different substances.
    MaterialIdentity recipientMaterial{};
    std::size_t recipientComposition{};
    VolumeAddress origin{};
    std::size_t originEvent{};
    std::size_t composition{};
    MaterialBalance amount{};
    MetricCube source{};
    MetricCube recipient{};
    Vector3Double sourceCenterMeters{};
    Vector3Double recipientCenterMeters{};
    double gravitationalEnergyChangeJoules{};
    double kineticEnergyChangeJoules{};
    double externalWorkJoules{};
    Vector3Double impulseKilogramMetersPerSecond{};
    Vector3Double angularImpulseKilogramSquareMetersPerSecond{};
    std::vector<VolumeAddress> sourceCells{};
    std::vector<VolumeAddress> recipientCells{};
    QuantityCount acousticKineticEnergy{};
    std::array<QuantityCount, 3> acousticMomentum{};
};
} // namespace derivean::world

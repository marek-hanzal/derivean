#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include "world-balance/schema/TransferRoute.hpp"

namespace derivean::world {

enum class FaceChannel { Advection, Contact };

// Integrated counts from one side of a shared face. [begin,end) uses the caller's
// common integer subdivision of a single physical interval, independent of ticks.
// Advection requests mass alone. Even a zero estimate can replace a coarse one.
// Contact carries signed heat and impulse separately from the transported matter.
struct FaceProposal {
    TransferRoute route;
    VolumeAddress sourceCell;
    VolumeAddress recipientCell;
    unsigned sourceSide{};
    MaterialBalance amount{};
    unsigned withheldBits{};
    std::uint64_t begin{};
    std::uint64_t end{1};
    FaceChannel channel{FaceChannel::Advection};
    bool operator==(const FaceProposal&) const = default;
};

} // namespace derivean::world

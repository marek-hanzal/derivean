#pragma once
#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::world {

// For private proposals only. An overflow rejects the complete proposal.
inline bool postChange(MaterialBalance& balance, const MaterialBalance& quantity, bool subtract = false) {
    const auto change = [subtract](auto& amount, auto delta) {
        return subtract ? !__builtin_sub_overflow(amount, delta, &amount)
                        : !__builtin_add_overflow(amount, delta, &amount);
    };
    return change(balance.mass, quantity.mass) && change(balance.internalEnergy, quantity.internalEnergy) &&
           change(balance.momentum[0], quantity.momentum[0]) && change(balance.momentum[1], quantity.momentum[1]) &&
           change(balance.momentum[2], quantity.momentum[2]);
}
} // namespace derivean::world

#pragma once

namespace derivean::world {

// Per-portion range and conversion contract in docs/architecture.md, Local material balances.
inline constexpr int massFractionBits = 50;
inline constexpr int internalEnergyFractionBits = 32;
inline constexpr int momentumFractionBits = 44;

} // namespace derivean::world

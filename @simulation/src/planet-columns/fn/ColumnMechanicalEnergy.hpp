#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::planetColumns {

// Authoritative per-column solid-Earth mechanical energy breakdown [J] for Extended Boussinesq total energy closure
// (Schubert, Turcotte & Olson 2001 Ch. 6.10; Turcotte & Schubert 2014 Ch. 6 Eq. 6.382).
struct ColumnMechanicalEnergyBreakdown {
    double gravitationalPotentialEnergyJoules = 0.0;
    double lithosphericKineticEnergyJoules = 0.0;
    double mantleKineticEnergyJoules = 0.0;

    [[nodiscard]] double totalMechanicalEnergyJoules() const noexcept {
        return gravitationalPotentialEnergyJoules + lithosphericKineticEnergyJoules + mantleKineticEnergyJoules;
    }
};

// Evaluates exact local lithospheric GPE plus lithospheric and convecting-mantle kinetic energy [J] for one column.
// Passing elapsedSeconds < 0 resolves columns.elapsedSeconds.
[[nodiscard]] ColumnMechanicalEnergyBreakdown computeColumnMechanicalEnergyBreakdown(
    const PlanetColumns& columns, std::uint32_t columnIndex, double elapsedSeconds = -1.0) noexcept;

// Stack-scoped re-entrancy-safe mechanical energy capture guard. On outermost entry, snapshots per-column mechanical
// energy components into a thread-local pooled buffer. Early error or cancellation exits release the nesting depth
// without mutating columns; successful operator completion calls reconcileColumnMechanicalEnergy explicitly.
struct ColumnMechanicalEnergyCapture {
    scratchMemory::ScopedPooledVector<double> beforeMechanicalComponentsJoules{};
    std::uint32_t capturedColumnCount = 0U;
    bool enteredNestingScope = false;
    bool pendingReconciliation = false;

    explicit ColumnMechanicalEnergyCapture(const PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);
    ~ColumnMechanicalEnergyCapture() noexcept;

    ColumnMechanicalEnergyCapture(const ColumnMechanicalEnergyCapture&) = delete;
    ColumnMechanicalEnergyCapture& operator=(const ColumnMechanicalEnergyCapture&) = delete;
    ColumnMechanicalEnergyCapture(ColumnMechanicalEnergyCapture&&) = delete;
    ColumnMechanicalEnergyCapture& operator=(ColumnMechanicalEnergyCapture&&) = delete;
};

// Closes exact local mechanical-to-internal energy transfer (viscous/gravitational dissipation Phi >= 0 when
// mechanical energy drops; buoyancy/expansion mechanical work W >= 0 when mechanical energy rises) against each
// modified column's mantle internal energy reservoir with 106-bit TwoSum remainder retention and deterministic
// chunked 1T == NT bitwise parity.
void reconcileColumnMechanicalEnergy(PlanetColumns& columns, ColumnMechanicalEnergyCapture& capture,
                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::planetColumns

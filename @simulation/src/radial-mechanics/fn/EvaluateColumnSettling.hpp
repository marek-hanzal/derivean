#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/schema/PrecomputedSpeciesPressure.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::radialMechanics {

struct ColumnSettlingContext {
    const world::MaterialFields* fields = nullptr;
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations;
    std::span<const double> speciesLogLiquidViscosities{};
    std::span<const double> speciesLogSolidReferenceViscosities{};
    std::span<const double> speciesMeltingExpansionFactors{};
    std::span<const double> cellCentroidRadiiMeters{};
    std::span<const double> enclosedShellMassesKilograms;
    std::span<const double> centralMassSnapshotKilograms;
    std::span<const double> cellPressuresPascals;
    std::span<const PrecomputedSpeciesPressure> cellSpeciesPressures{};
    std::span<const PrecomputedSpeciesPressure> interfaceSpeciesPressures{};
    double totalSolidAngleSteradians = 0.0;
    double stepDurationSeconds = 0.0;
    double maximumFractionPerSubstep = 0.45;
    double precomputedSaturationArgument = -1.0;
};

struct ColumnSettlingOutcome {
    double gravitationalHeatingJoules = 0.0;
    double settledDenseMassKilograms = 0.0;
    double centralEnergyDeltaJoules = 0.0;
    double maximumDrainageRatePerSecond = 0.0;
};

// Probes the maximum buoyancy drainage rate across all radial interfaces of one column without mutating state.
[[nodiscard]] double probeColumnMaximumDrainageRate(const ColumnSettlingContext& context,
                                                    std::span<const double> speciesMassesKilograms,
                                                    std::span<const double> cellTemperaturesKelvin,
                                                    std::span<const double> cellViscositiesPascalSeconds,
                                                    std::uint32_t columnIndex);

// Executes one simultaneous buoyancy settling substep across all radial interfaces of columnIndex,
// updating that column's cells in-place and writing its central-ball wedge deltas for deterministic reduction.
[[nodiscard]] ColumnSettlingOutcome advanceColumnSettlingSubstep(
    const ColumnSettlingContext& context, std::span<double> speciesMassesKilograms,
    std::span<double> cellEnergiesJoules, std::span<double> cellTemperaturesKelvin,
    std::span<double> cellViscositiesPascalSeconds, std::span<double> centralMassDeltaOutKilograms,
    std::uint32_t columnIndex, bool updateMobilityAfterSubstep);

} // namespace derivean::simulation::radialMechanics

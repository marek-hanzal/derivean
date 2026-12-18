#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

inline constexpr std::uint32_t invalidBuoyantMeltSpeciesSlot = 0xFFFFFFFFU;

struct BuoyantMeltSpeciesEntry {
    std::uint32_t componentKey = 0U;
    const thermodynamics::MaterialEquationOfState* equation = nullptr;
    std::uint32_t differentiationProductSlot = invalidBuoyantMeltSpeciesSlot;
    std::uint32_t differentiationRestiteSlot = invalidBuoyantMeltSpeciesSlot;
    const thermodynamics::MaterialEquationOfState* differentiationRestiteEquation = nullptr;
    double differentiationFraction = 0.0;
    double minimumDifferentiationPressurePascals = 0.0;
    double maximumDifferentiationPressurePascals = 0.0;
    double exsolutionPartitionBoost = 1.0;
    double referenceDensityKilogramsPerCubicMeter = 1.0;
    double logLiquidViscosity = 0.0;
    double rawLogLiquidViscosity = 0.0;
    double solidusAtZeroPressureKelvin = 0.0;
    double liquidusAtZeroPressureKelvin = 0.0;
    double volatileCondensationTemperatureKelvin = 0.0;
    bool isCondensableVolatile = false;
};

struct BuoyantMeltSpeciesCatalog {
    std::vector<std::uint32_t> componentKeys;
    std::vector<BuoyantMeltSpeciesEntry> entries;
};

struct BuoyantMeltTwoLayerSpeciesTable {
    BuoyantMeltSpeciesCatalog catalog;
    std::vector<double> sourceSpeciesMassesKilograms;
    std::vector<double> surfaceSpeciesMassesKilograms;
};

// Pre-indexed reusable per-worker scratch buffers eliminating all heap allocations inside volcanic substeps.
struct BuoyantMeltColumnScratch {
    std::vector<double> snapshotMassesKilograms;
    std::vector<const thermodynamics::MaterialEquationOfState*> snapshotEquations;
    std::vector<double> surfaceSnapshotMassesKilograms;
    std::vector<double> depositedMassBySpeciesKilograms;
    std::vector<std::uint32_t> probeSpeciesSlots;
    std::vector<double> probeLiquidMassesKilograms;
    std::vector<double> probeLiquidVolumesCubicMeters;
    std::vector<double> probeLiquidSpecificEnergiesJoulesPerKilogram;
};

[[nodiscard]] BuoyantMeltSpeciesCatalog buildBuoyantMeltSpeciesCatalog(
    std::span<const std::uint32_t> observedComponentKeys, std::span<const thermodynamics::ComponentLaw> laws);

// Unpacks ONLY the two volcanic exchange layers (K-2 source and K-1 surface) into compact column-major buffers.
[[nodiscard]] BuoyantMeltTwoLayerSpeciesTable unpackBuoyantMeltTwoLayerSpeciesTable(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue = nullptr);

// Repacks ONLY modified columns' K-2 and K-1 cells back into fields.components/componentOffsets in one linear pass.
[[nodiscard]] std::expected<void, std::string> repackBuoyantMeltTwoLayerSpeciesTable(
    const BuoyantMeltTwoLayerSpeciesTable& table, std::span<const std::uint8_t> modifiedColumns,
    world::MaterialFields& fields, std::string_view stageName);

} // namespace derivean::simulation::crustalTectonics

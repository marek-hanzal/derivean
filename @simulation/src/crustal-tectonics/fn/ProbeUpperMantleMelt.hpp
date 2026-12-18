#pragma once

#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalTectonics {

struct UpperMantleMeltProbe {
    std::uint32_t sourceCellIndex = 0U;
    double sourceTemperatureKelvin = 0.0;
    double liquidMassFraction = 0.0;
    double liquidVolumeFraction = 0.0;
    double percolationThreshold = 0.40;
    double liquidMassKilograms = 0.0;
    double liquidVolumeCubicMeters = 0.0;
    double meltDensityContrastKilogramsPerCubicMeter = 0.0;
    double ascendingMeltDensityKilogramsPerCubicMeter = 0.0;
    double sourceBulkDensityKilogramsPerCubicMeter = 0.0;
    double meltingBandWidthKelvin = 0.0;
    double meanLiquidViscosityPascalSeconds = 1.0;
    double meanDropletDiameterMeters = 0.01;
};

struct DenseCellTemperatureSnapshot {
    double totalMassKilograms = 0.0;
    double temperatureKelvin = 0.0;
};

// Solves cell temperature from dense species masses and internal energy, populating scratch snapshot buffers.
[[nodiscard]] DenseCellTemperatureSnapshot solveDenseCellTemperatureSnapshot(
    const BuoyantMeltSpeciesCatalog& catalog, std::span<const double> speciesMassesKilograms, double pressurePascals,
    double internalEnergyJoules, BuoyantMeltColumnScratch& scratch);

// Probes current post-convection partial melt state directly from dense species masses and internal energy
// at the cell's hydrostatic pressure using pre-indexed MaterialEquationOfState catalog entries.
[[nodiscard]] UpperMantleMeltProbe probeDenseUpperMantlePartialMelt(const BuoyantMeltSpeciesCatalog& catalog,
                                                                    std::span<const double> speciesMassesKilograms,
                                                                    std::uint32_t cellIndex, double pressurePascals,
                                                                    double internalEnergyJoules,
                                                                    BuoyantMeltColumnScratch& scratch);

// Re-stacks radial shell boundaries and centroids along one column from sourceCell outward after
// conservative magma-ascent / crustal-return shield volume redistribution.
void restackBuoyantMeltColumnVolumes(world::MaterialFields& fields, std::uint32_t columnIndex, std::uint32_t sourceCell,
                                     std::uint32_t surfaceCell, double netShieldVolumeCubicMeters) noexcept;

} // namespace derivean::simulation::crustalTectonics

#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Exact Airy + Pratt local isostatic balance down to common compensation depth Z_c = isostaticCompensationDepthMeters
// (Turcotte & Schubert 2014 Ch. 2 & Ch. 4; Jordan 1978; Schutt & Lesher 2006).
// Intentional simplification: local Airy-Pratt column compensation replaces full 2D flexural plate bending
// (D * nabla^4 w), which is exact at wavelengths >> flexural wavelength (~200-400 km, i.e. L5 column scale).
void computeColumnIsostasy(PlanetColumns& columns) noexcept {
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    columns.basaltThicknessMeters.resize(count, 0.0);
    columns.felsicThicknessMeters.resize(count, 0.0);
    columns.flexuralDeflectionMeters.assign(count, 0.0);
    columns.elevationMeters.resize(count, 0.0);
    if (count == 0U) {
        return;
    }

    const double basaltBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceBasaltDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceFelsicDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double keelBuoyancyFactor =
        cratonicKeelDensityDeficitKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;
    const double waterLoadFactor =
        referenceWaterDensityKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;

    // Compute solid-angle-weighted mean mantle temperature as common Pratt thermal reference at compensation depth Z_c.
    world::CompensatedSum weightedMantleTemperatureSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(weightedMantleTemperatureSum, solidAngle * columns.mantleTemperatureKelvin[columnIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double referenceMantleTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(weightedMantleTemperatureSum) / totalSolidAngle) : 1600.0;

    world::CompensatedSum weightedElevationSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
        const double basaltThickness = areaSquareMeters > 0.0
                                           ? columns.basaltMassKilograms[columnIndex] /
                                                 (referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters)
                                           : 0.0;
        const double felsicThickness = areaSquareMeters > 0.0
                                           ? columns.felsicMassKilograms[columnIndex] /
                                                 (referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters)
                                           : 0.0;
        const double waterThickness = areaSquareMeters > 0.0
                                          ? columns.waterMassKilograms[columnIndex] /
                                                (referenceWaterDensityKilogramsPerCubicMeter * areaSquareMeters)
                                          : 0.0;
        columns.basaltThicknessMeters[columnIndex] = basaltThickness;
        columns.felsicThicknessMeters[columnIndex] = felsicThickness;

        // Vertical Pratt buoyancy integrates down to the upper-asthenosphere compensation depth Z_c = 250 km
        // (capturing +/-0.5-1.5 km dynamic plume swells; Hager 1984; Hoggard et al. 2016), whereas horizontal plate
        // membrane GPE in ColumnIsostasy.hpp integrates strictly over the load-bearing lithosphere [0, H_L]:
        //   h_th = +alpha_V * Z_c * (T_m - T_ref) - 0.5 * alpha_V * H_L * max(0, T_m - T_surf)
        // Guarantees dh_th/dT_m = alpha_V * (Z_c - 0.5 * H_L) > 0 everywhere (hot mantle always floats higher).
        // Under Jordan's (1978) Isopycnic Hypothesis (matching ColumnIsostasy.hpp), depleted cratonic keels neutralize
        // the negative conductive-lid thermal subsidence without artificially levitating continents above isopycnic
        // equilibrium when H_L < H_keel.
        const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
        const double lithosphereThickness =
            std::min(columns.lithosphereThicknessMeters[columnIndex], isostaticCompensationDepthMeters);
        const double coolingContrastKelvin =
            std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
        const double plumeThermalElevationMeters = mantleThermalExpansionCoefficientPerKelvin *
                                                   isostaticCompensationDepthMeters *
                                                   (mantleTemperature - referenceMantleTemperatureKelvin);
        const double thermalLidSubsidenceMeters =
            0.5 * mantleThermalExpansionCoefficientPerKelvin * coolingContrastKelvin * lithosphereThickness;
        const double rawKeelUpliftMeters = keelBuoyancyFactor * columns.cratonicKeelThicknessMeters[columnIndex];
        const double netThermalLidSubsidenceMeters =
            (thermalLidSubsidenceMeters > 0.0 && rawKeelUpliftMeters > 0.0)
                ? smoothExcessAboveThresholdMeters(thermalLidSubsidenceMeters, rawKeelUpliftMeters,
                                                   0.05 * thermalLidSubsidenceMeters)
                : thermalLidSubsidenceMeters;

        const double rawElevationMeters = basaltBuoyancyFactor * basaltThickness +
                                          felsicBuoyancyFactor * felsicThickness + plumeThermalElevationMeters -
                                          netThermalLidSubsidenceMeters - waterLoadFactor * waterThickness;
        columns.elevationMeters[columnIndex] = rawElevationMeters;

        world::accumulate(weightedElevationSum, grid.cellSolidAnglesSteradians[columnIndex] * rawElevationMeters);
    }

    const double meanElevationMeters =
        totalSolidAngle > 0.0 ? (world::combined(weightedElevationSum) / totalSolidAngle) : 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        columns.elevationMeters[columnIndex] -= meanElevationMeters;
    }
}

} // namespace derivean::simulation::planetColumns

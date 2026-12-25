#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnHydrosphere {

// Single shared physical surface Bond albedo law across thermal evolution and atmosphere surface coupling
// (Budyko 1969; Sellers 1969; Perovich 1996, CRREL Monograph 96-1; Hartmann 2016; docs/credits.md):
// - Dry land columns (waterDepthMeters == 0.0) return exact bare-rock Bond albedo when terrestrialSnowCoverFraction ==
//   0.0, and smoothly blend linearly toward terrestrialSnowSurfaceBondAlbedo (0.65) with terrestrial snow cover.
// - Ice-free open water blends smoothly over [0, 0.5] m depth toward openOceanBondAlbedo (0.06).
// - Sea-ice-covered water blends linearly with surfaceIceFraction toward bare/melting sea ice (0.50) near freezing and
//   cold consolidated snow-covered pack ice (0.62) below 258.15 K, driving authentic Budyko-Sellers thermal feedback.
[[nodiscard]] inline double computeColumnSurfaceBondAlbedo(double basaltFraction, double felsicFraction,
                                                           double ironFraction, double waterDepthMeters,
                                                           double surfaceIceFraction, double surfaceTemperatureKelvin,
                                                           double terrestrialSnowCoverFraction = 0.0) noexcept {
    const double bareRockAlbedo = basaltFraction * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                                  felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo +
                                  ironFraction * thermodynamics::ironEquationOfState.surfaceBondAlbedo;
    if (!(waterDepthMeters > 0.0)) {
        const double clampedSnowCover =
            std::isfinite(terrestrialSnowCoverFraction) ? std::clamp(terrestrialSnowCoverFraction, 0.0, 1.0) : 0.0;
        if (!(clampedSnowCover > 0.0)) {
            return bareRockAlbedo;
        }
        return bareRockAlbedo + clampedSnowCover * (terrestrialSnowSurfaceBondAlbedo - bareRockAlbedo);
    }
    const double waterOpticalCoverage =
        math::evaluateSmoothStep(0.0, waterSurfaceAlbedoOpticalDepthMeters, waterDepthMeters);
    const double clampedIceFraction = std::clamp(surfaceIceFraction, 0.0, 1.0);
    const double coldSnowWeight =
        1.0 - math::evaluateSmoothStep(seaIceColdSnowAlbedoTemperatureKelvin, seaIceSeawaterFreezingPointKelvin,
                                       surfaceTemperatureKelvin);
    const double seaIceAlbedo =
        bareSeaIceBondAlbedo + coldSnowWeight * (coldSnowCoveredSeaIceBondAlbedo - bareSeaIceBondAlbedo);
    const double aquaticAlbedo = openOceanBondAlbedo + clampedIceFraction * (seaIceAlbedo - openOceanBondAlbedo);
    return bareRockAlbedo + waterOpticalCoverage * (aquaticAlbedo - bareRockAlbedo);
}

[[nodiscard]] inline double computeColumnSurfaceBondAlbedoAtIndex(const planetColumns::PlanetColumns& columns,
                                                                  std::size_t columnIndex,
                                                                  double terrestrialSnowCoverFraction = 0.0) noexcept {
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;
    const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
    const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
    const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
    const double cellArea = columns.grid->cellAreasSquareMeters[columnIndex];
    const double waterDepthMeters = cellArea > 0.0
                                        ? (columns.waterMassKilograms[columnIndex] /
                                           (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                                        : 0.0;
    return computeColumnSurfaceBondAlbedo(basaltFraction, felsicFraction, ironFraction, waterDepthMeters,
                                          columns.surfaceIceFraction[columnIndex],
                                          columns.surfaceTemperatureKelvin[columnIndex], terrestrialSnowCoverFraction);
}

// Archimedes floating sea-ice freeboard elevation above the local equipotential seawater surface [m]
// (Feistel & Wagner 2006 Ice Ih rho_ice = 916.7 kg/m^3 in Millero & Poisson 1981 / TEOS-10 reference seawater
// rho_sw = 1025.0 kg/m^3 -> ~10.57% of ice thickness rises above open water).
[[nodiscard]] inline double computeSeaIceFreeboardMeters(double columnIceMassKilograms,
                                                         double cellAreaSquareMeters) noexcept {
    if (!(columnIceMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0)) {
        return 0.0;
    }
    const double iceThicknessMeters =
        columnIceMassKilograms / (cellAreaSquareMeters * seaIceDensityKilogramsPerCubicMeter);
    return iceThicknessMeters * archimedesSeaIceFreeboardRatio;
}

} // namespace derivean::simulation::columnHydrosphere

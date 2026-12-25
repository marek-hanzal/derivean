#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-view/schema/SurfaceCausalAttribution.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "ui/planet/fn/InspectorFormatting.hpp"

#include <cmath>
#include <format>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline std::string formatMetersOrKilometers(double meters) {
    if (std::abs(meters) >= 1'000.0) {
        return std::format("{:.2f} km", meters * 1.0e-3);
    }
    return std::format("{:.1f} m", meters);
}

[[nodiscard]] inline std::string formatCausalAttributionGroups(
    const engine::planetView::SurfaceCausalAttribution& attribution) {
    constexpr double secondsPerJulianYear = simulation::chronology::secondsPerJulianYear;
    constexpr double millimetersPerYearScale = 1'000.0 * secondsPerJulianYear;
    constexpr double centimetersPerYearScale = 100.0 * secondsPerJulianYear;

    std::string lithologyRows;
    lithologyRows +=
        row("Sandstone / Shale",
            std::format("{} / {}", formatMetersOrKilometers(attribution.coarseSiliciclasticThicknessMeters),
                        formatMetersOrKilometers(attribution.fineSiliciclasticThicknessMeters)));
    lithologyRows += row("Carbonate / Evaporite",
                         std::format("{} / {:.1f} m", formatMetersOrKilometers(attribution.carbonateThicknessMeters),
                                     attribution.evaporiteThicknessMeters));
    lithologyRows += row("Biogenic carbonate", formatMetersOrKilometers(attribution.biogenicCarbonateThicknessMeters));
    lithologyRows += row("Lithification", formatPercent(attribution.sedimentLithificationFraction));
    lithologyRows +=
        row("Volcanic (Mafic / Felsic)",
            std::format("{} / {}", formatMetersOrKilometers(attribution.maficVolcanicEdificeThicknessMeters),
                        formatMetersOrKilometers(attribution.felsicVolcanicEdificeThicknessMeters)));
    lithologyRows += row("Glacial erosion", formatMetersOrKilometers(attribution.glacialErosionDepthMeters));
    lithologyRows += row("Impact fluence / burial",
                         std::format("{:.3g} /km² · {:.1f} m", attribution.impactFluencePerSquareKilometer,
                                     attribution.impactBurialDepthMeters));

    std::string climateRows;
    climateRows +=
        row("Water depth / Sea ice", std::format("{} · {}", formatMetersOrKilometers(attribution.waterDepthMeters),
                                                 formatPercent(attribution.surfaceIceFraction)));
    climateRows += row("Precipitation / Evaporation",
                       std::format("{:.0f} / {:.0f} mm/yr",
                                   attribution.grossPrecipitationMetersPerSecond * millimetersPerYearScale,
                                   attribution.potentialEvaporationMetersPerSecond * millimetersPerYearScale));
    climateRows += row("Aridity (Budyko) / Runoff", std::format("{:.2f} · {:.2g} m³/s", attribution.budykoAridityIndex,
                                                                attribution.runoffDischargeCubicMetersPerSecond));
    climateRows +=
        row("Snow / Glacier equilibrium", std::format("{} / {}", formatPercent(attribution.equilibriumSnowIceFraction),
                                                      formatPercent(attribution.equilibriumGlacierFraction)));
    climateRows +=
        row("Wind 10 m / Waves", std::format("{:.1f} m/s · {:.2f} m", attribution.windSpeedTenMetersPerSecond,
                                             attribution.significantWaveHeightMeters));
    const double oceanSpeedMetersPerSecond =
        std::hypot(attribution.oceanVelocityEastMetersPerSecond, attribution.oceanVelocityNorthMetersPerSecond);
    if (oceanSpeedMetersPerSecond > 1.0e-4 || std::abs(attribution.ekmanUpwellingVelocityMetersPerSecond) > 1.0e-9) {
        climateRows += row("Ocean flow / Upwelling", std::format("{:.2f} m/s · {:+.2e} m/s", oceanSpeedMetersPerSecond,
                                                                 attribution.ekmanUpwellingVelocityMetersPerSecond));
    }
    climateRows += row("Sand / Deflation", std::format("{} / {}", formatPercent(attribution.sandAccumulationPotential),
                                                       formatPercent(attribution.deflationLagPotential)));
    climateRows +=
        row("O₂ / Ozone (O₃)", std::format("{} · {:.1f} DU",
                                           attribution.oxygenPartialPressurePascals > 0.0
                                               ? formatAtmosphericPressure(attribution.oxygenPartialPressurePascals)
                                               : std::string{"0 Pa"},
                                           attribution.ozoneColumnDobsonUnits));
    if (attribution.buriedOrganicCarbonMassKilograms > 0.0 || attribution.crustalOxidizedOxygenMassKilograms > 0.0) {
        climateRows +=
            row("Buried C / Oxid. O₂", std::format("{:.2e} / {:.2e} kg", attribution.buriedOrganicCarbonMassKilograms,
                                                   attribution.crustalOxidizedOxygenMassKilograms));
    }
    climateRows += row("Soil / Biomass", std::format("{:.2f} m · {:.2f} kg C/m²", attribution.soilThicknessMeters,
                                                     attribution.vegetationBiomassKilogramsPerSquareMeter));
    climateRows += row("Leaf area / Canopy", std::format("{:.2f} · {}", attribution.leafAreaIndex,
                                                         formatPercent(attribution.canopyCoverFraction)));

    std::string tectonicRows;
    tectonicRows += row("Elevation (Macro / Flex / 3D)",
                        std::format("{:+.0f} / {:+.0f} / {:+.0f} m", attribution.macroElevationMeters,
                                    attribution.flexuralDeflectionMeters, attribution.multiscaleReliefDeltaMeters));
    tectonicRows +=
        row("Crust age", std::format("{:.1f} Myr", attribution.crustAgeSeconds / (1.0e6 * secondsPerJulianYear)));
    tectonicRows +=
        row("Lithosphere / Keel", std::format("{:.1f} / {:.1f} km", attribution.lithosphereThicknessMeters * 1.0e-3,
                                              attribution.cratonicKeelThicknessMeters * 1.0e-3));
    tectonicRows += row("Damage / Strain", std::format("{} · {:.2e} /s", formatPercent(attribution.brittleDamage),
                                                       attribution.strainRatePerSecond));
    tectonicRows += row("Convergence / Plate speed",
                        std::format("{:+.2e} /s · {:.2f} cm/yr", attribution.signedConvergencePerSecond,
                                    attribution.plateSpeedMetersPerSecond * centimetersPerYearScale));
    if (std::abs(attribution.slabPullLoadKilogramsPerSquareMeter) > 1.0) {
        tectonicRows +=
            row("Slab pull load", std::format("{:.3g} t/m²", attribution.slabPullLoadKilogramsPerSquareMeter * 1.0e-3));
    }

    std::string driverRows;
    driverRows += row("Albedo RGB", std::format("{:.2f}, {:.2f}, {:.2f}", attribution.matteAlbedoRed,
                                                attribution.matteAlbedoGreen, attribution.matteAlbedoBlue));
    driverRows += row("Roughness / Wetness", std::format("{:.2f} / {}", attribution.surfaceRoughness,
                                                         formatPercent(attribution.surfaceWetness)));
    driverRows += row("Snow / Bedrock strata", std::format("{} / {}", formatPercent(attribution.snowIceCover),
                                                           formatPercent(attribution.exposedBedrockStrata)));
    driverRows +=
        row("Canyon / Cliff / Dunes",
            std::format("{} / {} / {}", formatPercent(attribution.canyonWallExposure),
                        formatPercent(attribution.seaCliffExposureWeight), formatPercent(attribution.duneSandWeight)));
    driverRows +=
        row("Cirque / Moraine / Volcanic",
            std::format("{} / {} / {}", formatPercent(attribution.glacialCirqueWallWeight),
                        formatPercent(attribution.glacialMoraineWeight),
                        formatPercent(std::max(attribution.volcanicConeWeight, attribution.volcanicCalderaWeight))));
    if (attribution.sandstoneRockCityWeight > 0.01 || attribution.karstTowerWeight > 0.01 ||
        attribution.seaCliffArchWeight > 0.01) {
        driverRows += row("Formations (City / Karst / Arch)",
                          std::format("{} / {} / {}", formatPercent(attribution.sandstoneRockCityWeight),
                                      formatPercent(attribution.karstTowerWeight),
                                      formatPercent(attribution.seaCliffArchWeight)));
    }

    return group("Lithology", lithologyRows) + group("Climate & Water", climateRows) +
           group("Tectonics & Provenance", tectonicRows) + group("3D Surface Drivers", driverRows);
}

} // namespace derivean::application::ui

#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

namespace {

[[nodiscard]] double computeEffectiveContinentalPoreHydrationFraction(const PlanetColumns& columns,
                                                                      std::uint32_t columnIndex,
                                                                      double planetaryHydrationFraction) noexcept {
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    const double resolvedHydrationFraction =
        planetaryHydrationFraction < 0.0
            ? computePlanetarySurfaceHydrationFraction(columns, columns.surfaceTemperatureKelvin[columnIndex])
            : planetaryHydrationFraction;
    if (!(resolvedHydrationFraction > 0.0)) {
        return 0.0;
    }
    // Smooth C^infinity liquid-water triple-point pressure gate (P_triple = 611.657 Pa; Wagner & Pruss 2002 IAPWS-95):
    // equals 0.0 in vacuum, dry CO2, frozen cryosphere, or supercritical worlds, and ~0.994 at 1 bar wet Earth.
    const double pressurePascals = columns.atmosphere.surfacePressurePascals;
    const double liquidPressureGate =
        pressurePascals / (pressurePascals + atmosphereState::waterTriplePointPressurePascals);
    return std::clamp(resolvedHydrationFraction, 0.0, 1.0) * liquidPressureGate;
}

} // namespace

ContinentalBrittleSupport computeContinentalBrittleSupportForThickness(const PlanetColumns& columns,
                                                                       std::uint32_t columnIndex,
                                                                       double felsicThickness, double elapsedSeconds,
                                                                       double planetaryHydrationFraction) noexcept {
    // Dry anhydrous quartz/cratonic upper crust transitions to ductile creep at ~350 C (623 K; Kohlstedt, Evans &
    // Mackwell 1995), whereas fluid-saturated non-cratonic continental crust transitions at the ~300 C (573 K)
    // intracontinental seismogenic cutoff (Chen & Molnar 1983; Sibson 1982; Scholz 2002; Maggi et al. 2000).
    constexpr double dryQuartzBrittleDuctileTransitionKelvin = 623.0;
    constexpr double hydratedQuartzBrittleDuctileTransitionKelvin = 573.0;
    constexpr double frictionCoefficient = 0.60;
    constexpr double rockCohesionPascals = 20.0e6;
    constexpr double damageCohesionWeakeningFraction = 0.85;
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;

    const auto lithosphereGeometry = computeColumnLithosphereGeometry(columns, columnIndex);
    // Hubbert & Rubey (1959) / Brace & Kohlstedt (1980) / Kohlstedt, Evans & Mackwell (1995) / Yardley & Valley (1997)
    // hydrostatic pore-fluid pressure (lambda_p = rho_w / rho_c ~ 0.353) and wet quartz BDT (573 K) weaken fluid-
    // saturated non-cratonic arcs and passive continental margins, whereas dry impermeable depleted Archean cratonic
    // shield cores (>= 60 km keel) and dry/vacuum planets retain dry lithostatic overburden and 623 K BDT.
    const double effectiveHydrationFraction =
        computeEffectiveContinentalPoreHydrationFraction(columns, columnIndex, planetaryHydrationFraction);
    const double depletedCratonDryFraction = math::evaluateSmoothStep(
        0.0, cratonicKeelStiffeningScaleMeters, lithosphereGeometry.effectiveSubMohoKeelThicknessMeters);
    const double poreFluidWetFraction = effectiveHydrationFraction * (1.0 - depletedCratonDryFraction);
    const double quartzBrittleDuctileTransitionKelvin =
        dryQuartzBrittleDuctileTransitionKelvin -
        poreFluidWetFraction * (dryQuartzBrittleDuctileTransitionKelvin - hydratedQuartzBrittleDuctileTransitionKelvin);

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    if (!(felsicThickness > 1.0) || surfaceTemperature >= quartzBrittleDuctileTransitionKelvin) {
        return {};
    }

    const double continentalRadiogenicWattsPerCubicMeter =
        computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(elapsedSeconds);
    const double thermalLidMeters = std::max(lithosphereGeometry.thermalLithosphereThicknessMeters, 1000.0);
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double surfaceGeothermKelvinPerMeter = computeColumnSurfaceGeothermKelvinPerMeter(
        surfaceTemperature, columns.mantleTemperatureKelvin[columnIndex], felsicThickness, thermalLidMeters,
        elapsedSeconds, lithosphereGeometry.totalCrustThicknessMeters, crustalThermalResistance, basaltThickness);
    const double effectiveCrustConductivity = computeStratifiedCrustalConductivityWattsPerMeterKelvin(
        lithosphereGeometry.totalCrustThicknessMeters, crustalThermalResistance, basaltThickness, felsicThickness);
    const double quadraticCoefficient = continentalRadiogenicWattsPerCubicMeter / (2.0 * effectiveCrustConductivity);
    const double deltaTemperature = quartzBrittleDuctileTransitionKelvin - surfaceTemperature;

    double brittleThicknessMeters = felsicThickness;
    if (surfaceGeothermKelvinPerMeter > 1.0e-9) {
        const double discriminant = surfaceGeothermKelvinPerMeter * surfaceGeothermKelvinPerMeter -
                                    4.0 * quadraticCoefficient * deltaTemperature;
        if (discriminant > 0.0) {
            // Numerically stable Citardauq root of a*z^2 - g_0*z + deltaT = 0.
            brittleThicknessMeters =
                (2.0 * deltaTemperature) / (surfaceGeothermKelvinPerMeter + std::sqrt(discriminant));
        }
    }
    brittleThicknessMeters = std::clamp(brittleThicknessMeters, 0.0, felsicThickness);

    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + frictionCoefficient * frictionCoefficient);
    const double sineFriction = frictionCoefficient * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double brittleDamage =
        columnIndex < columns.brittleDamage.size() ? std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0) : 0.0;
    const double effectiveCohesionPascals =
        rockCohesionPascals * (1.0 - damageCohesionWeakeningFraction * brittleDamage);
    const double cohesionInterceptPascals = (2.0 * effectiveCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double normalFaultFactor = (2.0 * sineFriction) / (1.0 + sineFriction);
    const double effectiveOverburdenDensity =
        felsicDensity - poreFluidWetFraction * referenceWaterDensityKilogramsPerCubicMeter;
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double supportForce = cohesionInterceptPascals * brittleThicknessMeters +
                                0.5 * normalFaultFactor * effectiveOverburdenDensity * gravity *
                                    brittleThicknessMeters * brittleThicknessMeters;
    return ContinentalBrittleSupport{
        .brittleCrustThicknessMeters = brittleThicknessMeters,
        .integratedSupportForceNewtonsPerMeter = supportForce,
    };
}

ContinentalBrittleSupport computeContinentalBrittleSupport(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                           double elapsedSeconds,
                                                           double planetaryHydrationFraction) noexcept {
    return computeContinentalBrittleSupportForThickness(
        columns, columnIndex, columns.felsicThicknessMeters[columnIndex], elapsedSeconds, planetaryHydrationFraction);
}

double computeContinentalLithosphereSupportForThicknesses(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                          double basaltThickness, double felsicThickness,
                                                          double elapsedSeconds,
                                                          double planetaryHydrationFraction) noexcept {
    // Kohlstedt, Evans & Mackwell (1995) / Burov & Diament (1995) / Afonso & Ranalli (2004): wet sub-continental
    // olivine retains significant yield strength up to ~650 C (923 K) while melt-depleted dry Archean cratonic
    // harzburgite keels (>= 60 km) retain strength up to ~700 C (973 K; Hirth & Kohlstedt 1996; Peslier et al. 2010),
    // keeping normal 33-40 km passive continental margins stable while allowing hot > 50 km orogens (T_Moho > 1100 K)
    // to collapse gravitationally.
    constexpr double dryOlivineBrittleDuctileTransitionKelvin = 973.0;
    constexpr double hydratedOlivineBrittleDuctileTransitionKelvin = 923.0;
    constexpr double mantlePeierlsYieldLimitPascals = 300.0e6;
    constexpr double normalFaultStressFactor = 0.6794; // 2*sin(atan(0.6)) / (1 + sin(atan(0.6)))

    const double surfaceIronThickness = computeColumnSurfaceIronThicknessMeters(columns, columnIndex);
    const double silicateAndIronThickness = std::max(0.0, columns.basaltThicknessMeters[columnIndex]) +
                                            std::max(0.0, columns.felsicThicknessMeters[columnIndex]) +
                                            surfaceIronThickness;
    const double nonSilicateAndPoreThickness =
        columnIndex < columns.crustalTotalThicknessMeters.size()
            ? std::max(0.0, columns.crustalTotalThicknessMeters[columnIndex] - silicateAndIronThickness)
            : 0.0;
    const double totalCrustThicknessMeters = std::max(0.0, felsicThickness) + std::max(0.0, basaltThickness) +
                                             surfaceIronThickness + nonSilicateAndPoreThickness;
    const auto lithosphereGeometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, totalCrustThicknessMeters);
    if (!(felsicThickness > 1.0) && !(lithosphereGeometry.effectiveSubMohoKeelThicknessMeters > 1.0)) {
        return 0.0;
    }
    const double resolvedHydrationFraction =
        planetaryHydrationFraction < 0.0
            ? computePlanetarySurfaceHydrationFraction(columns, columns.surfaceTemperatureKelvin[columnIndex])
            : planetaryHydrationFraction;
    const auto crustSupport = computeContinentalBrittleSupportForThickness(columns, columnIndex, felsicThickness,
                                                                           elapsedSeconds, resolvedHydrationFraction);
    double totalSupportForce = crustSupport.integratedSupportForceNewtonsPerMeter;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double thermalLidMeters = std::max(lithosphereGeometry.thermalLithosphereThicknessMeters, 1000.0);
    const double mohoDepthMeters = lithosphereGeometry.totalCrustThicknessMeters;
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double mohoTemperatureKelvin =
        computeColumnMohoTemperatureKelvin(surfaceTemperature, mantleTemperature, felsicThickness, mohoDepthMeters,
                                           thermalLidMeters, elapsedSeconds, crustalThermalResistance, basaltThickness);

    // Non-cratonic sub-arc / passive-margin mantle lithosphere on hydrated ocean planets yields at the ~923 K
    // wet olivine transition (Kohlstedt, Evans & Mackwell 1995; Burov & Diament 1995; Afonso & Ranalli 2004), whereas
    // melt-depleted Archean cratonic harzburgite keels (>= 60 km) and dry planets retain the 973 K dry transition
    // (Hirth & Kohlstedt 1996; Peslier et al. 2010).
    const double effectiveHydrationFraction =
        computeEffectiveContinentalPoreHydrationFraction(columns, columnIndex, resolvedHydrationFraction);
    const double depletedCratonDryFraction = math::evaluateSmoothStep(
        0.0, cratonicKeelStiffeningScaleMeters, lithosphereGeometry.effectiveSubMohoKeelThicknessMeters);
    const double subMohoWetFraction = effectiveHydrationFraction * (1.0 - depletedCratonDryFraction);
    const double olivineBrittleDuctileTransitionKelvin =
        dryOlivineBrittleDuctileTransitionKelvin -
        subMohoWetFraction * (dryOlivineBrittleDuctileTransitionKelvin - hydratedOlivineBrittleDuctileTransitionKelvin);

    if (mohoTemperatureKelvin < olivineBrittleDuctileTransitionKelvin && thermalLidMeters > mohoDepthMeters) {
        const double subMohoThicknessMeters = thermalLidMeters - mohoDepthMeters;
        const double subMohoGeothermKelvinPerMeter =
            (mantleTemperature - mohoTemperatureKelvin) / subMohoThicknessMeters;
        double subMohoStrongThicknessMeters = subMohoThicknessMeters;
        if (subMohoGeothermKelvinPerMeter > 1.0e-9) {
            subMohoStrongThicknessMeters = std::clamp((olivineBrittleDuctileTransitionKelvin - mohoTemperatureKelvin) /
                                                          subMohoGeothermKelvinPerMeter,
                                                      0.0, subMohoThicknessMeters);
        }
        const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
        const double midpointDepthMeters = mohoDepthMeters + 0.5 * subMohoStrongThicknessMeters;
        const double byerleeNormalStressPascals =
            normalFaultStressFactor * referenceMantleDensityKilogramsPerCubicMeter * gravity * midpointDepthMeters;
        const double effectiveMantleYieldPascals = std::min(byerleeNormalStressPascals, mantlePeierlsYieldLimitPascals);
        totalSupportForce += effectiveMantleYieldPascals * subMohoStrongThicknessMeters;
    }

    return totalSupportForce;
}

double computeContinentalLithosphereSupportNewtonsPerMeter(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                           double elapsedSeconds,
                                                           double planetaryHydrationFraction) noexcept {
    return computeContinentalLithosphereSupportForThicknesses(
        columns, columnIndex, columns.basaltThicknessMeters[columnIndex], columns.felsicThicknessMeters[columnIndex],
        elapsedSeconds, planetaryHydrationFraction);
}

} // namespace derivean::simulation::planetColumns

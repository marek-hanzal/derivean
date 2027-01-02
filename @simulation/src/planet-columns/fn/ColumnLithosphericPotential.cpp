#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planetColumns {
namespace {

struct ConductiveLidBalance {
    double lithosphereThicknessMeters = 0.0;
    double conductiveLidDeficitNewtonsPerMeter = 0.0;
    double netConductiveLidDeficitNewtonsPerMeter = 0.0;
    double realizedKeelNeutralizationNewtonsPerMeter = 0.0;
};

// Jordan (1975, 1978, 1988) isopycnic sub-Moho keel neutralization of the conductive + radiogenic thermal lid deficit
// (Jaupart & Mareschal 2003; Lachenbruch & Morgan 1990; Lee, Luffi & Chin 2011): integrates the exact depth moment
//   U_lid = (1/6) * rho_m * g * alpha_m * [DeltaT * H_L^2 - DeltaT_rad * (H_L^2 - 0.5 * H_f^2)]
// matching ColumnGeotherm.hpp and ColumnIsostasy.hpp identically, and places the chemically depleted harzburgite keel
// (60 kg/m^3) strictly below the Moho inside [H_crust, H_L] without reversing sign. Shared identically by lithospheric
// GPE, Kaus GPE stiffness, and authoritative total mechanical energy balance.
[[nodiscard]] ConductiveLidBalance computeConductiveLidBalanceForStratifiedCrust(
    const PlanetColumns& columns, std::uint32_t columnIndex, double totalCrustThicknessMeters,
    double totalCrustMassPerAreaKilogramsPerSquareMeter, double felsicThicknessMeters, double basaltThicknessMeters,
    double crustalThermalResistanceSquareMeterKelvinPerWatt, double elapsedSeconds) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double crustThickness = std::max(0.0, totalCrustThicknessMeters);
    const auto lithosphereGeometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, crustThickness);
    const auto thermalProfile = computeColumnSubMohoThermalProfileForDimensions(
        columns.surfaceTemperatureKelvin[columnIndex], columns.mantleTemperatureKelvin[columnIndex], crustThickness,
        lithosphereGeometry.thermalLithosphereThicknessMeters, lithosphereGeometry.effectiveSubMohoKeelThicknessMeters,
        felsicThicknessMeters, basaltThicknessMeters, crustalThermalResistanceSquareMeterKelvinPerWatt, elapsedSeconds);
    const double lithosphereThickness = thermalProfile.thermalLithosphereThicknessMeters;
    const double effectiveFelsicInLid = thermalProfile.effectiveFelsicInLidThicknessMeters;
    const double lithosphereSquared = lithosphereThickness * lithosphereThickness;
    const double conductiveLidDeficit = (1.0 / 6.0) * mantleDensity * gravity * thermalExpansionCoefficient *
                                        (thermalProfile.coolingContrastKelvin * lithosphereSquared -
                                         thermalProfile.radiogenicTemperatureRiseKelvin *
                                             (lithosphereSquared - 0.5 * effectiveFelsicInLid * effectiveFelsicInLid));
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double effectiveKeelDepthMeters = thermalProfile.effectiveSubMohoKeelThicknessMeters;
    const double crustRootDepthMeters = std::max(0.0, totalCrustMassPerAreaKilogramsPerSquareMeter) / mantleDensity;
    const double rawKeelNeutralization =
        gravity * keelDeficit * effectiveKeelDepthMeters *
        (crustRootDepthMeters + 0.5 * (1.0 - keelDeficit / mantleDensity) * effectiveKeelDepthMeters);
    const double netConductiveLidDeficit =
        conductiveLidDeficit > 0.0
            ? smoothExcessAboveThreshold(conductiveLidDeficit, rawKeelNeutralization, 0.05 * conductiveLidDeficit)
            : 0.0;
    return ConductiveLidBalance{
        .lithosphereThicknessMeters = lithosphereThickness,
        .conductiveLidDeficitNewtonsPerMeter = conductiveLidDeficit,
        .netConductiveLidDeficitNewtonsPerMeter = netConductiveLidDeficit,
        .realizedKeelNeutralizationNewtonsPerMeter = std::max(0.0, conductiveLidDeficit - netConductiveLidDeficit),
    };
}

// Exact depth-integrated horizontal gravitational potential energy U_GPE [N/m] over ALL conserved stratigraphic
// horizons (mafic, felsic, clastics, carbonates, evaporites, iron, and pore fluid):
//   U_GPE,crust = g * sum_u h_u * (W_above,u + 0.5 * M_u) - g * M_crust^2 / (2 * rho_m)
// Symmetric with Airy vertical buoyancy z_Airy = H_c - M_c / rho_m so thickened carbonate platforms or porous basins
// generate exact horizontal gravitational spreading forces instead of unphysical vertical spikes.
[[nodiscard]] double computeColumnCrustalAndLidPotentialNewtonsPerMeter(
    const PlanetColumns& columns, const ConductiveLidBalance& lidBalance, double totalCrustMassPerArea,
    double crustalHydrostaticMomentKilogramsPerMeter) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double clampedMass = std::max(0.0, totalCrustMassPerArea);
    const double clampedMoment = std::max(0.0, crustalHydrostaticMomentKilogramsPerMeter);
    const double crustalPotential = gravity * (clampedMoment - (clampedMass * clampedMass) / (2.0 * mantleDensity));
    // Pure conservative gravitational potential energy U_GPE: intact continental passive-margin resistance is enforced
    // via pairwise antisymmetric Molnar & Lyon-Caen (1988) edge resistance on crustAndLidDeltaGpe in
    // SolvePlateVelocity.hpp.
    return -lidBalance.netConductiveLidDeficitNewtonsPerMeter + crustalPotential;
}

struct ColumnLithosphericPotentialTerms {
    double plumePotentialNewtonsPerMeter = 0.0;
    double plumeThermalPressureSensitivityNewtonsPerMeterKelvin = 0.0;
    double crustAndLidPotentialNewtonsPerMeter = 0.0;
};

[[nodiscard]] ColumnLithosphericPotentialTerms computeColumnLithosphericPotentialTerms(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    double resolvedElapsedSeconds) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double totalCrustThickness = columns.crustalTotalThicknessMeters[columnIndex];
    const double totalCrustMassPerArea = columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex];
    const double hydrostaticMoment = columns.crustalHydrostaticMomentKilogramsPerMeter[columnIndex];
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const auto lidBalance = computeConductiveLidBalanceForStratifiedCrust(
        columns, columnIndex, totalCrustThickness, totalCrustMassPerArea, felsicThickness, basaltThickness,
        crustalThermalResistance, resolvedElapsedSeconds);

    // Exact depth-integrated Pratt lithospheric mantle thermal pressure anomaly Delta P(z) = rho_m g alpha (Z_c - z) *
    // (T_m - T_ref) across the load-bearing lithosphere [0, H_L] (with H_L = min(lithosphereThickness, Z_c)):
    //   C_plume(H_L) = rho_m * g * alpha * (Z_c * H_L - 0.5 * H_L^2)  [N/(m*K)]
    //   int_0^{H_L} Delta P(z) dz = C_plume(H_L) * (T_m - T_ref)      [N/m].
    const double lithosphereThickness = lidBalance.lithosphereThicknessMeters;
    const double plumeThermalPressureSensitivity =
        mantleDensity * gravity * thermalExpansionCoefficient *
        (isostaticCompensationDepthMeters * lithosphereThickness - 0.5 * lithosphereThickness * lithosphereThickness);
    return ColumnLithosphericPotentialTerms{
        .plumePotentialNewtonsPerMeter =
            plumeThermalPressureSensitivity * (mantleTemperature - referenceMantleTemperatureKelvin),
        .plumeThermalPressureSensitivityNewtonsPerMeterKelvin = plumeThermalPressureSensitivity,
        .crustAndLidPotentialNewtonsPerMeter = computeColumnCrustalAndLidPotentialNewtonsPerMeter(
            columns, lidBalance, totalCrustMassPerArea, hydrostaticMoment),
    };
}

} // namespace

ColumnLithosphericGpeComponents computeColumnLithosphericGpeComponents(const PlanetColumns& columns,
                                                                       std::uint32_t columnIndex,
                                                                       double referenceMantleTemperatureKelvin,
                                                                       double elapsedSeconds,
                                                                       double planetaryHydrationFraction) noexcept {
    const double resolvedElapsedSeconds = elapsedSeconds < 0.0 ? columns.elapsedSeconds : elapsedSeconds;
    const auto potentialTerms = computeColumnLithosphericPotentialTerms(
        columns, columnIndex, referenceMantleTemperatureKelvin, resolvedElapsedSeconds);
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double supportForce =
        felsicThickness > 1.0
            ? computeContinentalLithosphereSupportForThicknesses(columns, columnIndex, basaltThickness, felsicThickness,
                                                                 resolvedElapsedSeconds, planetaryHydrationFraction)
            : 0.0;
    return ColumnLithosphericGpeComponents{
        .plumeGpeNewtonsPerMeter = potentialTerms.plumePotentialNewtonsPerMeter,
        .plumeThermalPressureSensitivityNewtonsPerMeterKelvin =
            potentialTerms.plumeThermalPressureSensitivityNewtonsPerMeterKelvin,
        .crustAndLidGpeNewtonsPerMeter = potentialTerms.crustAndLidPotentialNewtonsPerMeter,
        .continentalSupportForceNewtonsPerMeter = supportForce,
    };
}

double computeColumnLithosphericGpeNewtonsPerMeter(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                   double referenceMantleTemperatureKelvin, double elapsedSeconds,
                                                   double planetaryHydrationFraction) noexcept {
    const auto components = computeColumnLithosphericGpeComponents(
        columns, columnIndex, referenceMantleTemperatureKelvin, elapsedSeconds, planetaryHydrationFraction);
    return components.plumeGpeNewtonsPerMeter + components.crustAndLidGpeNewtonsPerMeter;
}

double computeColumnLithosphericGravitationalPotentialEnergyPerSquareMeter(const PlanetColumns& columns,
                                                                           std::uint32_t columnIndex,
                                                                           double elapsedSeconds) noexcept {
    constexpr double referenceMantleTemperatureKelvin =
        thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;
    const double resolvedElapsedSeconds = elapsedSeconds < 0.0 ? columns.elapsedSeconds : elapsedSeconds;
    const auto potentialTerms = computeColumnLithosphericPotentialTerms(
        columns, columnIndex, referenceMantleTemperatureKelvin, resolvedElapsedSeconds);
    return potentialTerms.plumePotentialNewtonsPerMeter + potentialTerms.crustAndLidPotentialNewtonsPerMeter;
}

double computeColumnCrustalGpeStiffnessNewtonsPerMeter(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                       double elapsedSeconds) noexcept {
    const double resolvedElapsedSeconds = elapsedSeconds < 0.0 ? columns.elapsedSeconds : elapsedSeconds;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double totalCrustThickness = columns.crustalTotalThicknessMeters[columnIndex];
    const double totalCrustMassPerArea = columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex];
    const double hydrostaticMoment = columns.crustalHydrostaticMomentKilogramsPerMeter[columnIndex];
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    if (!(totalCrustThickness > 0.0) || !(totalCrustMassPerArea > 0.0)) {
        return 0.0;
    }
    constexpr double relativePerturbation = 1.0e-5;
    const double upperScale = 1.0 + relativePerturbation;
    const double lowerScale = 1.0 - relativePerturbation;
    const auto upperLidBalance = computeConductiveLidBalanceForStratifiedCrust(
        columns, columnIndex, totalCrustThickness * upperScale, totalCrustMassPerArea * upperScale,
        felsicThickness * upperScale, basaltThickness * upperScale, crustalThermalResistance * upperScale,
        resolvedElapsedSeconds);
    const auto lowerLidBalance = computeConductiveLidBalanceForStratifiedCrust(
        columns, columnIndex, totalCrustThickness * lowerScale, totalCrustMassPerArea * lowerScale,
        felsicThickness * lowerScale, basaltThickness * lowerScale, crustalThermalResistance * lowerScale,
        resolvedElapsedSeconds);
    const double upperPotential = computeColumnCrustalAndLidPotentialNewtonsPerMeter(
        columns, upperLidBalance, totalCrustMassPerArea * upperScale, hydrostaticMoment * upperScale * upperScale);
    const double lowerPotential = computeColumnCrustalAndLidPotentialNewtonsPerMeter(
        columns, lowerLidBalance, totalCrustMassPerArea * lowerScale, hydrostaticMoment * lowerScale * lowerScale);
    return std::max(0.0, (upperPotential - lowerPotential) / (2.0 * relativePerturbation));
}

} // namespace derivean::simulation::planetColumns

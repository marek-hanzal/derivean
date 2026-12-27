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

// Jordan (1978) isopycnic sub-Moho keel neutralization of the conductive thermal lid deficit: places the chemically
// depleted harzburgite keel strictly below the Moho inside [H_crust, H_L] with exact depth-integrated buoyancy moment,
// remaining strictly bounded without reversing sign. Shared identically by lithospheric GPE and Kaus GPE stiffness.
[[nodiscard]] ConductiveLidBalance computeConductiveLidBalanceForCrustThicknesses(const PlanetColumns& columns,
                                                                                  std::uint32_t columnIndex,
                                                                                  double basaltThickness,
                                                                                  double felsicThickness) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double clampedBasaltThickness = std::max(0.0, basaltThickness);
    const double clampedFelsicThickness = std::max(0.0, felsicThickness);
    const double surfaceIronThickness = computeColumnSurfaceIronThicknessMeters(columns, columnIndex);
    const double crustThickness = clampedBasaltThickness + clampedFelsicThickness + surfaceIronThickness;
    const auto lithosphereGeometry =
        computeColumnLithosphereGeometryForCrustThickness(columns, columnIndex, crustThickness);
    const double lithosphereThickness = lithosphereGeometry.thermalLithosphereThicknessMeters;
    const double conductiveLidDeficit = (1.0 / 6.0) * mantleDensity * gravity * thermalExpansionCoefficient *
                                        coolingContrast * lithosphereThickness * lithosphereThickness;
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double effectiveKeelDepthMeters = lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
    const double crustRootDepthMeters =
        (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity) * clampedFelsicThickness +
        (referenceBasaltDensityKilogramsPerCubicMeter / mantleDensity) * clampedBasaltThickness +
        (referenceIronDensityKilogramsPerCubicMeter / mantleDensity) * surfaceIronThickness;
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

[[nodiscard]] double computeColumnCrustalAndLidPotentialNewtonsPerMeter(const PlanetColumns& columns,
                                                                        const ConductiveLidBalance& lidBalance,
                                                                        double basaltThickness,
                                                                        double felsicThickness) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltPotential =
        0.5 * gravity * basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness;
    const double felsicFactor = 0.5 * gravity * felsicDeficit * (1.0 - felsicDeficit / mantleDensity);
    const double rawFelsicPotential = felsicFactor * felsicThickness * felsicThickness;
    const double basaltFelsicCrossPotential = gravity * basaltDeficit *
                                              (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity) *
                                              basaltThickness * felsicThickness;

    const double rawCrustalFelsicPotential = rawFelsicPotential + basaltFelsicCrossPotential;
    // Pure conservative gravitational potential energy U_GPE: never subtract spatially varying lithospheric strength
    // F_support(x) from scalar U_GPE (which would introduce phantom -grad(F_support) body forces); intact continental
    // passive-margin resistance is enforced via pairwise antisymmetric Molnar & Lyon-Caen (1988) edge resistance on
    // crustAndLidDeltaGpe in SolvePlateVelocity.hpp.
    return -lidBalance.netConductiveLidDeficitNewtonsPerMeter + basaltPotential + rawCrustalFelsicPotential;
}

} // namespace

ColumnLithosphericGpeComponents computeColumnLithosphericGpeComponents(const PlanetColumns& columns,
                                                                       std::uint32_t columnIndex,
                                                                       double referenceMantleTemperatureKelvin,
                                                                       double elapsedSeconds) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansionCoefficient = mantleThermalExpansionCoefficientPerKelvin;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const auto lidBalance =
        computeConductiveLidBalanceForCrustThicknesses(columns, columnIndex, basaltThickness, felsicThickness);

    // Exact depth-integrated Pratt lithospheric mantle thermal pressure anomaly Delta P(z) = rho_m g alpha (Z_c - z) *
    // (T_m - T_ref) across the load-bearing lithosphere [0, H_L] (with H_L = min(lithosphereThickness, Z_c)):
    //   C_plume(H_L) = rho_m * g * alpha * (Z_c * H_L - 0.5 * H_L^2)  [N/(m*K)]
    //   int_0^{H_L} Delta P(z) dz = C_plume(H_L) * (T_m - T_ref)      [N/m].
    // By Leibniz's rule, the true horizontal pressure-gradient force over a sloping base z = H_L(x) includes the basal
    // hydrostatic traction +Delta P(H_L) * grad_s(H_L), canceling grad_s(H_L) identically:
    //   F_plume = -int_0^{H_L} grad_s(Delta P(z)) dz = -C_plume(H_L) * grad_s(T_m).
    const double lithosphereThickness = lidBalance.lithosphereThicknessMeters;
    const double plumeThermalPressureSensitivity =
        mantleDensity * gravity * thermalExpansionCoefficient *
        (isostaticCompensationDepthMeters * lithosphereThickness - 0.5 * lithosphereThickness * lithosphereThickness);
    const double plumeLithospherePotential =
        plumeThermalPressureSensitivity * (mantleTemperature - referenceMantleTemperatureKelvin);
    const double crustAndLidPotential =
        computeColumnCrustalAndLidPotentialNewtonsPerMeter(columns, lidBalance, basaltThickness, felsicThickness);
    const double supportForce = felsicThickness > 1.0
                                    ? computeContinentalLithosphereSupportForThicknesses(
                                          columns, columnIndex, basaltThickness, felsicThickness, elapsedSeconds)
                                    : 0.0;
    return ColumnLithosphericGpeComponents{
        .plumeGpeNewtonsPerMeter = plumeLithospherePotential,
        .plumeThermalPressureSensitivityNewtonsPerMeterKelvin = plumeThermalPressureSensitivity,
        .crustAndLidGpeNewtonsPerMeter = crustAndLidPotential,
        .continentalSupportForceNewtonsPerMeter = supportForce,
    };
}

double computeColumnLithosphericGpeNewtonsPerMeter(const PlanetColumns& columns, std::uint32_t columnIndex,
                                                   double referenceMantleTemperatureKelvin,
                                                   double elapsedSeconds) noexcept {
    const auto components =
        computeColumnLithosphericGpeComponents(columns, columnIndex, referenceMantleTemperatureKelvin, elapsedSeconds);
    return components.plumeGpeNewtonsPerMeter + components.crustAndLidGpeNewtonsPerMeter;
}

double computeColumnCrustalGpeStiffnessNewtonsPerMeter(const PlanetColumns& columns,
                                                       std::uint32_t columnIndex) noexcept {
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(basaltThickness > 0.0) && !(felsicThickness > 0.0)) {
        return 0.0;
    }
    constexpr double relativePerturbation = 1.0e-5;
    const double upperBasaltThickness = basaltThickness * (1.0 + relativePerturbation);
    const double upperFelsicThickness = felsicThickness * (1.0 + relativePerturbation);
    const double lowerBasaltThickness = basaltThickness * (1.0 - relativePerturbation);
    const double lowerFelsicThickness = felsicThickness * (1.0 - relativePerturbation);
    const auto upperLidBalance = computeConductiveLidBalanceForCrustThicknesses(
        columns, columnIndex, upperBasaltThickness, upperFelsicThickness);
    const auto lowerLidBalance = computeConductiveLidBalanceForCrustThicknesses(
        columns, columnIndex, lowerBasaltThickness, lowerFelsicThickness);
    const double upperPotential = computeColumnCrustalAndLidPotentialNewtonsPerMeter(
        columns, upperLidBalance, upperBasaltThickness, upperFelsicThickness);
    const double lowerPotential = computeColumnCrustalAndLidPotentialNewtonsPerMeter(
        columns, lowerLidBalance, lowerBasaltThickness, lowerFelsicThickness);
    return std::max(0.0, (upperPotential - lowerPotential) / (2.0 * relativePerturbation));
}

} // namespace derivean::simulation::planetColumns

#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::seismicMechanics {

// Authoritative local elastic and brittle strength properties derived from EOS equations of state.
struct LocalCrustalElasticProperties {
    double densityKilogramsPerCubicMeter = 2950.0;
    double bulkModulusPascals = 6.5e10;
    double shearModulusPascals = 3.9e10;
    double lameFirstParameterPascals = 3.9e10;
    double primaryWaveSpeedMetersPerSecond = 6296.0;
    double shearWaveSpeedMetersPerSecond = 3636.0;
    double rayleighWaveSpeedMetersPerSecond = 3343.0;
    double internalFrictionCoefficient = 0.72;
    double cohesionPascals = 8.0e6;
    double plasticDamage = 0.0;
    double strainRateInvariantPerSecond = 0.0;
    glm::vec3 surfaceMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
};

// Strictly material-first probe of whether authoritative planetary state has genuine shallow molten silicate.
// On cold dry rock, hasAuthoritativeShallowMelt is strictly false and all melt/heat/donor fields are identically zero.
struct AuthoritativeMeltAvailabilitySample {
    bool hasAuthoritativeShallowMelt = false;
    bool hasValidDonorCellIndex = false;
    std::uint32_t donorCellIndex = 0U;
    double donorCatchmentAreaSquareMeters = 0.0;
    double meltTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double availableMeltThicknessMeters = 0.0;
    double initialTransferableMeltVolumeCubicMeters = 0.0;
    double initialTransferableMeltMassKilograms = 0.0;
    double initialTransferableMeltEnthalpyJoules = 0.0;
    double liquidMassFraction = 0.0;
    double surfaceSkinTemperatureKelvin = 290.0;
    double densityKilogramsPerCubicMeter = 2950.0;
    double specificHeatJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double liquidViscosityPascalSeconds = 100.0;
    double thermalEmissivity = 0.90;
    glm::vec3 meltMatteAlbedoRgb{0.052f, 0.044f, 0.038f};
};

// Computes exact isotropic elastic moduli and body/surface wave speeds from density and bulk modulus.
// Strictly preserves zero shear rigidity (mu = 0, v_S = 0, v_R = 0) and true liquid bulk modulus for liquids.
[[nodiscard]] LocalCrustalElasticProperties computeElasticWaveSpeedsFromEquationOfState(
    double densityKilogramsPerCubicMeter, double bulkModulusPascals, double internalFrictionCoefficient,
    double cohesionPascals, double plasticDamage, double strainRateInvariantPerSecond,
    const glm::vec3& surfaceMatteAlbedoRgb, bool isLiquidPhase = false) noexcept;

// Queries authoritative L_surface crustal species, strain rate, damage, and equation-of-state moduli for a world-fixed
// surface Voronoi cell index.
[[nodiscard]] LocalCrustalElasticProperties sampleCrustalElasticPropertiesForCell(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief,
    std::uint32_t surfaceCellIndex) noexcept;

// Queries authoritative L_surface crustal species, strain rate, damage, and equation-of-state moduli at unitDirection.
[[nodiscard]] LocalCrustalElasticProperties sampleLocalCrustalElasticProperties(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief,
    const glm::dvec3& unitDirection) noexcept;

// Material-first probe of pressurized shallow subsurface melt or active surface liquid at unitDirection.
// Never invents heat or melt on cold dry rock.
[[nodiscard]] AuthoritativeMeltAvailabilitySample sampleAuthoritativeShallowMeltAvailability(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief,
    const glm::dvec3& unitDirection) noexcept;

} // namespace derivean::engine::seismicMechanics

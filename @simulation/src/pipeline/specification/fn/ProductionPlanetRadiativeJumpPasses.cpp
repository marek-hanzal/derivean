#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include <array>

namespace derivean::simulation::pipeline {

namespace {

constexpr std::uint8_t kPlanetJumpMantleDiffusionGroup = 1U;
constexpr std::uint8_t kPlanetRadiativeJumpGroup = 2U;

constexpr std::array<SimulationPassSpecification, 9> kProductionPlanetRadiativeJumpPasses = {{
    {
        "planet_radiative_jump_mantle_lateral_diffusion",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion,
        kPlanetJumpMantleDiffusionGroup,
    },
    {
        "radiative_cooling_jump",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget | SimulationFieldMask::SimulationClock,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeCoolingJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "solar_insolation_jump",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetSolarInsolationJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_atmosphere_radiation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::PlanetaryAtmosphere,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereRadiation,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_atmosphere_tracer",
        SimulationPassKind::Process,
        SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::PlanetaryAtmosphereTracer,
        {"planet_radiative_jump_atmosphere_radiation"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_radiogenic_heating",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_radiative_jump_mantle_lateral_diffusion"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"radiative_cooling_jump", "solar_insolation_jump", "planet_radiative_jump_atmosphere_radiation", "planet_radiative_jump_radiogenic_heating"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetInteriorGeothermalJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "thermodynamic_phase_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"planet_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_differentiation_and_isostasy",
        SimulationPassKind::Process,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness |
            SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::BedrockElevation | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        {"thermodynamic_phase_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy,
        kPlanetRadiativeJumpGroup,
    },
}};

} // namespace

std::span<const SimulationPassSpecification> productionPlanetRadiativeJumpPassSpecifications() noexcept {
    return kProductionPlanetRadiativeJumpPasses;
}

} // namespace derivean::simulation::pipeline

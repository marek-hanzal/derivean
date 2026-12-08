#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include <array>

namespace derivean::simulation::pipeline {

namespace {

constexpr std::uint8_t kPlanetEdgeFluxGroup = 1U;
constexpr std::uint8_t kPlanetMantleDiffusionGroup = 2U;
constexpr std::uint8_t kPlanetCellUpdateGroup = 3U;
constexpr std::uint8_t kPlanetAtmosphereEdgeFluxGroup = 4U;
constexpr std::uint8_t kPlanetAtmosphereTracerEdgeFluxGroup = 5U;
constexpr std::uint8_t kPlanetAtmosphereTracerLimiterGroup = 6U;
constexpr std::uint8_t kPlanetAtmosphereTracerCellUpdateGroup = 7U;
constexpr std::uint8_t kPlanetAtmosphereCellUpdateGroup = 8U;

constexpr std::array<SimulationPassSpecification, 17> kProductionPlanetStepPasses = {{
    {
        "planet_edge_flux",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::None,
        {},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetEdgeFlux,
        kPlanetEdgeFluxGroup,
    },
    {
        "planet_mantle_lateral_diffusion",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_edge_flux"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetMantleLateralDiffusion,
        kPlanetMantleDiffusionGroup,
    },
    {
        "planet_continuum_advection",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {"planet_edge_flux"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetContinuumAdvection,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_radiative_cooling",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"planet_continuum_advection"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeCooling,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_solar_insolation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"planet_continuum_advection"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetSolarInsolation,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_atmosphere_radiation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::PlanetaryAtmosphere,
        {"planet_continuum_advection"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereRadiation,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_radiogenic_heating",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_mantle_lateral_diffusion"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiogenicHeating,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"planet_radiative_cooling", "planet_solar_insolation", "planet_atmosphere_radiation", "planet_radiogenic_heating"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetInteriorGeothermal,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"planet_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::PlanetThermodynamicEquilibration,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_coriolis_rotation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::SolidFraction,
        SimulationFieldMask::Momentum,
        {"planet_thermodynamic_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetCoriolisRotation,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_rheology_drag",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::Temperature |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::Momentum,
        {"planet_coriolis_rotation"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRheologyDrag,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_crustal_differentiation_and_isostasy",
        SimulationPassKind::Process,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness |
            SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::BedrockElevation | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        {"planet_rheology_drag"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_atmosphere_edge_flux",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::BedrockElevation |
            SimulationFieldMask::PlanetaryAtmosphere,
        SimulationFieldMask::None,
        {"planet_crustal_differentiation_and_isostasy"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereEdgeFlux,
        kPlanetAtmosphereEdgeFluxGroup,
    },
    {
        "planet_atmosphere_tracer_edge_flux",
        SimulationPassKind::Process,
        SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::None,
        {"planet_atmosphere_edge_flux"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereTracerEdgeFlux,
        kPlanetAtmosphereTracerEdgeFluxGroup,
    },
    {
        "planet_atmosphere_tracer_limiter",
        SimulationPassKind::Process,
        SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::None,
        {"planet_atmosphere_tracer_edge_flux"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereTracerLimiter,
        kPlanetAtmosphereTracerLimiterGroup,
    },
    {
        "planet_atmosphere_tracer_cell_update",
        SimulationPassKind::Process,
        SimulationFieldMask::PlanetaryAtmosphere | SimulationFieldMask::PlanetaryAtmosphereTracer,
        SimulationFieldMask::PlanetaryAtmosphereTracer,
        {"planet_crustal_differentiation_and_isostasy", "planet_atmosphere_tracer_limiter"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereTracerCellUpdate,
        kPlanetAtmosphereTracerCellUpdateGroup,
    },
    {
        "planet_atmosphere_cell_update",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::BedrockElevation |
            SimulationFieldMask::PlanetaryAtmosphere,
        SimulationFieldMask::PlanetaryAtmosphere,
        {"planet_atmosphere_edge_flux", "planet_atmosphere_tracer_cell_update"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetAtmosphereCellUpdate,
        kPlanetAtmosphereCellUpdateGroup,
    },
}};

} // namespace

std::span<const SimulationPassSpecification> productionPlanetStepPassSpecifications() noexcept {
    return kProductionPlanetStepPasses;
}

} // namespace derivean::simulation::pipeline

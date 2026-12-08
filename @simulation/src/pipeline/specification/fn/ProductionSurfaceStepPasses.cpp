#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include <array>

namespace derivean::simulation::pipeline {

namespace {

constexpr std::uint8_t kSurfaceContinuumStepGroup = 1U;
constexpr std::uint8_t kSurfaceTwoWayCouplingGroup = 2U;
constexpr std::uint8_t kSurfaceCouplingRefluxGroup = 3U;
constexpr std::uint8_t kSurfaceRadiativeJumpGroup = 4U;
constexpr std::uint8_t kSurfaceAnchorInteriorGroup = 5U;

constexpr std::array<SimulationPassSpecification, 14> kProductionSurfaceStepPasses = {{
    {
        "surface_continuum_step",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceContinuumStep,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_continuum_step"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceThermodynamicEquilibration,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_coriolis_rotation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::SolidFraction,
        SimulationFieldMask::Momentum,
        {"surface_thermodynamic_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceCoriolisRotation,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_rheology_drag",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::Temperature |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::Momentum,
        {"surface_coriolis_rotation"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceRheologyDrag,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_two_way_coupling",
        SimulationPassKind::Boundary,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {"surface_rheology_drag"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceTwoWayCoupling,
        kSurfaceTwoWayCouplingGroup,
    },
    {
        "surface_coupling_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_two_way_coupling"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration,
        kSurfaceTwoWayCouplingGroup,
    },
    {
        "surface_coupling_reflux",
        SimulationPassKind::Boundary,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::BoundaryLedger | SimulationFieldMask::SolidFraction |
            SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::BoundaryLedger,
        {"surface_coupling_thermodynamic_equilibration"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceCouplingReflux,
        kSurfaceCouplingRefluxGroup,
    },
    {
        "surface_reflux_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_coupling_reflux"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration,
        kSurfaceCouplingRefluxGroup,
    },
    {
        "surface_radiative_cooling",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"surface_reflux_thermodynamic_equilibration"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceRadiativeCooling,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_solar_insolation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"surface_reflux_thermodynamic_equilibration"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceSolarInsolation,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"surface_radiative_cooling", "surface_solar_insolation"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceInteriorGeothermal,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_radiative_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_anchor_interior_step",
        SimulationPassKind::Process,
        SimulationFieldMask::AnchorInteriorEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        SimulationFieldMask::AnchorInteriorEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"surface_radiative_thermodynamic_equilibration"},
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceAnchorInteriorStep,
        kSurfaceAnchorInteriorGroup,
    },
    {
        "surface_anchor_interior_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_anchor_interior_step"},
        SimulationFieldMask::None,
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration,
        kSurfaceAnchorInteriorGroup,
    },
}};

} // namespace

std::span<const SimulationPassSpecification> productionSurfaceStepPassSpecifications() noexcept {
    return kProductionSurfaceStepPasses;
}

} // namespace derivean::simulation::pipeline
